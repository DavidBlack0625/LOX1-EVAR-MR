#!/usr/bin/env python3
"""OLR1 MR reanalysis using official per-effect eQTLGen N/AF and signed EUR LD."""
import csv, gzip, json, math
from pathlib import Path
import numpy as np
from scipy.stats import norm, chi2

HERE=Path(__file__).resolve().parent
BASE=HERE.parent if HERE.name=='processed' else HERE
PROC=HERE if HERE.name=='processed' else BASE
def readcsv(p):
    with open(p) as f: return list(csv.DictReader(f))

# Official eQTLGen significant cis-eQTL results (31 OLR1 variants).
eqtl={r['SNP']:r for r in readcsv(PROC/'eqtlgen_OLR1_significant_20191211.csv')}
# Official empirical frequency of the assessed allele (AlleleB).
want=set(eqtl)
af={}
with gzip.open(BASE/'raw/eqtlgen_SNP_AF_20180718.txt.gz','rt') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        if r['SNP'] in want: af[r['SNP']]=r
# Harmonised FinnGen R12 outcome effects, oriented to the eQTL assessed allele.
outcome={r['snp']:r for r in readcsv(PROC/'finngen_R12_OLR1_31_harmonised.csv') if r['status']=='included'}
ldmeta={r['snp']:r for r in readcsv(PROC/'LD_31_EUR_metadata.csv')}
order=[r['snp'] for r in readcsv(PROC/'LD_31_EUR_metadata.csv')]
Rdf=readcsv(PROC/'LD_signed_r_31_EUR.csv')
ldorder=list(Rdf[0].keys())[1:]
assert set(ldorder)==set(order)
R_ld=np.array([[float(r[s]) for s in ldorder] for r in Rdf])
perm=[ldorder.index(s) for s in order]
R=R_ld[np.ix_(perm,perm)]
assert np.isfinite(R).all() and np.allclose(R,R.T) and np.allclose(np.diag(R),1)
R2df=readcsv(PROC/'LD_r2_31_EUR.csv')
R2ld=np.array([[float(r[s]) for s in ldorder] for r in R2df])
R2=R2ld[np.ix_(perm,perm)]

# Confirm eQTL assessed allele and allele-frequency file allele agree.
inst={}
for s in order:
    e=eqtl[s]; a=af[s]; g=outcome[s]
    assert e['AssessedAllele']==g['eqtl_EA'], s
    assert e['OtherAllele']==g['eqtl_OA'], s
    if e['AssessedAllele']==a['AlleleB'] and e['OtherAllele']==a['AlleleA']:
        f=float(a['AlleleB_all']); af_orientation='AssessedAllele_is_AlleleB'
    elif e['AssessedAllele']==a['AlleleA'] and e['OtherAllele']==a['AlleleB']:
        f=1-float(a['AlleleB_all']); af_orientation='AssessedAllele_is_AlleleA_complemented'
    else:
        raise AssertionError(f'AF allele mismatch {s}: {e["AssessedAllele"]}/{e["OtherAllele"]} vs {a["AlleleA"]}/{a["AlleleB"]}')
    grch38={r['SNP']:r for r in readcsv(PROC/'snps31_grch38.csv')}
    assert int(e['SNPPos'])==int(a['hg19_pos'])==int(ldmeta[s]['hg19_pos']), s
    assert int(g['pos'])==int(grch38[s]['GRCh38 position']), s
    z=float(e['Zscore']); N=int(e['NrSamples'])
    denom=2*f*(1-f)*(N+z*z)
    beta=z/math.sqrt(denom); se=1/math.sqrt(denom)
    inst[s]=dict(snp=s,EA=e['AssessedAllele'],OA=e['OtherAllele'],hg19_pos=int(e['SNPPos']),
                 Z=z,N=N,AF_assessed=f,AF_orientation=af_orientation,beta_per_allele=beta,se_per_allele=se,
                 F=z*z,R2=z*z/(N+z*z),p_eqtl=float(e['Pvalue']),
                 beta_AAA=float(g['beta_EA']),se_AAA=float(g['se_EA']),p_AAA=float(g['p_EA']),
                 FDR=float(e['FDR']),bonferroni_p=float(e['BonferroniP']))

# Save complete instrument audit.
with open(PROC/'OLR1_31_official_instrument_audit.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(next(iter(inst.values())))); w.writeheader(); w.writerows(inst.values())

compset=BASE/'variants24_correlated_comparison_set.csv'
if not compset.exists(): compset=PROC/'variants24_correlated_comparison_set.csv'
wald24=[r['snp'] for r in readcsv(compset)]
reps5=['rs2010655','rs2896042','rs11053632','rs7315597','rs7313061']

def estimate(names, scale='per_allele', generalized=False):
    idx=[order.index(s) for s in names]
    bx=np.array([inst[s]['Z'] if scale=='Z' else inst[s]['beta_per_allele'] for s in names])
    by=np.array([inst[s]['beta_AAA'] for s in names])
    sey=np.array([inst[s]['se_AAA'] for s in names])
    if generalized:
        RR=R[np.ix_(idx,idx)]
        omega=np.outer(sey,sey)*RR
        cond=float(np.linalg.cond(omega))
        if cond>1e10:
            return dict(n=len(names),scale=scale,method='GIVW',beta=float('nan'),se=float('nan'),
                        OR=float('nan'),CI_low=float('nan'),CI_high=float('nan'),p=float('nan'),
                        Q=None,Q_df=None,Q_p=None,omega_condition_number=cond,status='not estimated because the covariance matrix is rank-deficient')
        inv=np.linalg.inv(omega)
        denom=float(bx@inv@bx)
        if denom<=0:
            return dict(n=len(names),scale=scale,method='GIVW',beta=float('nan'),se=float('nan'),
                        OR=float('nan'),CI_low=float('nan'),CI_high=float('nan'),p=float('nan'),
                        Q=None,Q_df=None,Q_p=None,omega_condition_number=cond,status='not estimated because the information is non-positive')
        b=float(bx@inv@by/denom); se=float(math.sqrt(1/denom))
        Q=None; qdf=None; qp=None
    else:
        cond=None
        w=1/sey**2
        b=float(np.sum(w*bx*by)/np.sum(w*bx*bx)); se=float(math.sqrt(1/np.sum(w*bx*bx)))
        resid=by-b*bx
        Q=float(np.sum(w*resid**2)); qdf=len(names)-1; qp=float(chi2.sf(Q,qdf))
    z=b/se; p=float(2*norm.sf(abs(z)))
    lo,hi=math.exp(b-1.96*se),math.exp(b+1.96*se)
    return dict(n=len(names),scale=scale,method='GIVW' if generalized else 'IVW',beta=b,se=se,
                OR=math.exp(b),CI_low=lo,CI_high=hi,p=p,Q=Q,Q_df=qdf,Q_p=qp,
                omega_condition_number=cond,status='estimated')

sets={'all24':wald24,'reps5':reps5,'reps4_excluding_rs11053632':[s for s in reps5 if s!='rs11053632'],
      'block_reps5':['rs11053653','rs11053632','rs7313061','rs2896042','rs7315597'],
      'genomewide7':[s for s in wald24 if inst[s]['p_eqtl']<5e-8]}
summary=[]
for setname,names in sets.items():
    for scale in ['Z','per_allele']:
        summary.append(dict(set=setname,**estimate(names,scale,False)))
        summary.append(dict(set=setname,**estimate(names,scale,True)))
# Leave-one-representative-out IVW on the primary block-representative set.
for drop in sets['block_reps5']:
    names=[s for s in sets['block_reps5'] if s!=drop]
    summary.append(dict(set='block_reps5_LOO_drop_'+drop,**estimate(names,'per_allele',False)))
# Leave-one-representative-out IVW on the five-low-correlation-representative sensitivity set.
for drop in reps5:
    names=[s for s in reps5 if s!=drop]
    summary.append(dict(set='reps5_LOO_drop_'+drop,**estimate(names,'per_allele',False)))
# Leave-one-variant-out IVW for the full 24-variant comparison set.
for drop in wald24:
    names=[s for s in wald24 if s!=drop]
    summary.append(dict(set='all24_LOO_drop_'+drop,**estimate(names,'per_allele',False)))
with open(PROC/'MR_summary.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(summary[0])); w.writeheader(); w.writerows(summary)
for r in summary:
    print(r)

# Block reconstruction using signed-LD squared threshold r2>=0.5.
parent=list(range(len(order)))
def find(x):
    while parent[x]!=x:
        parent[x]=parent[parent[x]]; x=parent[x]
    return x
def union(a,b):
    a,b=find(a),find(b)
    if a!=b: parent[b]=a
for i in range(len(order)):
    for j in range(i):
        if R2[i,j]>=0.5: union(i,j)
blocks={}
for i,s in enumerate(order): blocks.setdefault(find(i),[]).append(s)
with open(PROC/'LD_blocks_reconstructed.json','w') as f:
    json.dump(list(blocks.values()),f,indent=2)
print('LD blocks:',list(blocks.values()))
print('Official N range:',min(x['N'] for x in inst.values()),max(x['N'] for x in inst.values()))
print('F range:',min(x['F'] for x in inst.values()),max(x['F'] for x in inst.values()))
print('p_eqtl >1e-5:',[(s,x['p_eqtl']) for s,x in inst.items() if x['p_eqtl']>1e-5])
