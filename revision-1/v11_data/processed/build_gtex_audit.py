#!/usr/bin/env python3
"""Audit GTEx v8 OLR1 eQTL results; descriptive only, not an MR validation analysis."""
import csv, json
from pathlib import Path
HERE=Path(__file__).resolve().parent
BASE=HERE.parent if HERE.name=='processed' else HERE
PROC=HERE if HERE.name=='processed' else BASE
with open(PROC/'snps31_grch38.csv') as f:
    snps={r['SNP']:r for r in csv.DictReader(f)}
# Ensembl GRCh38 OLR1 gene body; transcript TSS is the end coordinate on the minus strand.
gene_start, gene_end = 10156240, 10172143
out=[]
for tissue,label in [('Artery_Tibial','Artery – Tibial'),('Artery_Coronary','Artery – Coronary'),('Artery_Aorta','Artery – Aorta')]:
    data=json.load(open(BASE/f'raw/gtex_v8_OLR1_{tissue}.json'))['data']
    for r in data:
        s=r['snpId']
        if s not in snps: continue
        p=int(r['pos'])
        dist_gene=gene_start-p if p<gene_start else (p-gene_end if p>gene_end else 0)
        dist_tss=abs(p-gene_end)
        out.append(dict(tissue=label,tissue_id=tissue,snp=s,variant_id=r['variantId'],pos=p,
                        distance_to_gene_body_bp=dist_gene,distance_to_TSS_bp=dist_tss,
                        within_gene_plus_10kb=dist_gene<=10000,nes=r['nes'],p_nominal=r['pValue'],
                        status='retained_descriptive' if dist_gene<=10000 else 'excluded_distance_gt10kb'))
with open(PROC/'gtex_v8_OLR1_31_snp_audit.csv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
for tissue in sorted({x['tissue'] for x in out}):
    rows=[x for x in out if x['tissue']==tissue]
    print(tissue,'n_matched',len(rows),'n_within_gene_plus_10kb',sum(x['within_gene_plus_10kb'] for x in rows))
    for x in rows: print(x['snp'],x['distance_to_gene_body_bp'],x['distance_to_TSS_bp'],x['nes'],x['p_nominal'],x['status'])
print('Note: GTEx API supplies normalized effect size and nominal p, but not slope SE or MAF; no GTEx MR is performed.')
