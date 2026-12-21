#!/usr/bin/env python3
import csv,json,math
from pathlib import Path
import numpy as np
from scipy.stats import norm
HERE=Path(__file__).resolve().parent
P=HERE if HERE.name=='processed' else HERE
def rd(p):
 with open(p) as f:return list(csv.DictReader(f))
inst={r['snp']:r for r in rd(P/'OLR1_31_official_instrument_audit.csv')}
meta=rd(P/'LD_31_EUR_metadata.csv'); order=[r['snp'] for r in meta]
r2rows=rd(P/'LD_r2_31_EUR.csv'); ldorder=list(r2rows[0])[1:]
R2ld=np.array([[float(r[s]) for s in ldorder] for r in r2rows]); perm=[ldorder.index(s) for s in order]; R2=R2ld[np.ix_(perm,perm)]
rows=[]
for th in [0.5,0.3,0.2,0.1,0.05,0.01]:
 parent=list(range(len(order)))
 def find(x):
  while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
  return x
 def union(a,b):
  a,b=find(a),find(b)
  if a!=b:parent[b]=a
 for i in range(len(order)):
  for j in range(i):
   if R2[i,j]>=th:union(i,j)
 blocks={}
 for i,s in enumerate(order):blocks.setdefault(find(i),[]).append(s)
 reps=[min(v,key=lambda s:float(inst[s]['p_eqtl'])) for v in blocks.values()]
 maxr2=max([R2[order.index(a),order.index(b)] for i,a in enumerate(reps) for b in reps[:i]] or [0])
 bx=np.array([float(inst[s]['beta_per_allele']) for s in reps]); by=np.array([float(inst[s]['beta_AAA']) for s in reps]); w=1/np.array([float(inst[s]['se_AAA']) for s in reps])**2
 b=float(np.sum(w*bx*by)/np.sum(w*bx*bx)); se=float(math.sqrt(1/np.sum(w*bx*bx))); p=float(2*norm.sf(abs(b/se)))
 rows.append(dict(threshold=th,n_blocks=len(blocks),n_reps=len(reps),max_r2_between_reps=maxr2,beta=b,SE=se,OR=math.exp(b),CI_low=math.exp(b-1.96*se),CI_high=math.exp(b+1.96*se),p=p,representatives=';'.join(reps),block_sizes=';'.join(str(len(v)) for v in blocks.values())))
with open(P/'LD_threshold_sensitivity.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for r in rows:print(r)
