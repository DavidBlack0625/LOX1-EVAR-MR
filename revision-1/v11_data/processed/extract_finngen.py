#!/usr/bin/env python3
"""Extract and harmonise OLR1 instrument outcome associations from FinnGen R12."""
import csv
import gzip
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent if HERE.name == 'processed' else HERE
PROC = HERE if HERE.name == 'processed' else BASE
with open(PROC/'snps31_grch38.csv') as f:
    snps = list(csv.DictReader(f))
wanted = {r['SNP'] for r in snps}
found = {}
with gzip.open(BASE/'raw/finngen_R12_I9_ABAORTANEUR.gz', 'rt') as f:
    rd = csv.DictReader(f, delimiter='\t')
    for r in rd:
        ids = set(r['rsids'].split(';')) & wanted
        if ids:
            for s in ids:
                if s in found:
                    raise RuntimeError(f'duplicate rsID {s}')
                found[s] = r
missing = wanted - found.keys()
rows = []
for r in snps:
    s = r['SNP']
    ea, oa = r['EA/OA'].split('/')
    if s not in found:
        rows.append(dict(snp=s, status='missing'))
        continue
    g = found[s]
    # FinnGen R12 uses GRCh38; positions were independently verified in snps31_grch38.csv.
    ref, alt = g['ref'], g['alt']
    if ea == alt and oa == ref:
        sign = 1
    elif ea == ref and oa == alt:
        sign = -1
    else:
        raise RuntimeError(f'allele mismatch {s}: eQTL {ea}/{oa}, FinnGen {ref}/{alt}')
    rows.append(dict(snp=s, status='included', chrom=g['#chrom'], pos=g['pos'],
                     ref=ref, alt=alt, eqtl_EA=ea, eqtl_OA=oa,
                     beta_EA=sign*float(g['beta']), se_EA=float(g['sebeta']),
                     p_EA=float(g['pval']), af_alt=float(g['af_alt']),
                     cases_af_alt=float(g['af_alt_cases']), controls_af_alt=float(g['af_alt_controls']),
                     nearest_genes=g['nearest_genes']))
with open(PROC/'finngen_R12_OLR1_31_harmonised.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader(); w.writerows(rows)
print('n_total', len(rows), 'n_included', sum(x['status']=='included' for x in rows), 'n_missing', len(missing))
print('missing', sorted(missing))
for x in rows:
    if x['status']=='included':
        print(x['snp'], x['beta_EA'], x['se_EA'], x['p_EA'])
