#!/usr/bin/env python3
"""Extract OLR1 variants from AAAgen 2023 and run external-outcome MR.

AAAgen README: positions are hg19; ref/alt are non-effect/effect alleles.
Effectsize_SD is used as the per-variant standard error. Effects are oriented
to the eQTLGen assessed allele. This is an analysis in an independent outcome
dataset (no FinnGen cohort contributes to the AAAgen meta-analysis); it is not
an independent exposure validation because the same OLR1 instrument set is used.
"""
import csv, gzip, math
from pathlib import Path
import numpy as np
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
BASE = HERE.parent if HERE.name == "processed" else HERE
PROC = HERE if HERE.name == "processed" else BASE
RAW = BASE / "raw" / "AAAgen_sumstat_complete.txt.gz"
SOURCE = "https://csg.sph.umich.edu/willer/public/AAAgen2023/results/meta-AAAgen-final-sumstat.txt.gz"
PRIMARY = ["rs11053653", "rs11053632", "rs7313061", "rs2896042", "rs7315597"]

def rd(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))

inst = {r["snp"]: r for r in rd(PROC / "OLR1_31_official_instrument_audit.csv")}
meta = {r["snp"]: r for r in rd(PROC / "LD_31_EUR_metadata.csv")}
bypos = {}
for s, r in meta.items():
    bypos.setdefault((r["hg19_pos"], "12"), []).append(s)

found = {}
maxpos = max(int(r["hg19_pos"]) for r in meta.values())
with gzip.open(RAW, "rt") as fh:
    header = next(fh).rstrip("\n").split("\t")
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if len(f) < 10:
            continue
        chrom, pos = f[0], f[1]
        if chrom == "12" and int(pos) > maxpos:
            break
        candidates = bypos.get((pos, chrom), [])
        if not candidates:
            continue
        ref, alt = f[2], f[3]
        for s in candidates:
            ea, oa = inst[s]["EA"], inst[s]["OA"]
            if ref == ea and alt == oa:
                sign = -1.0; match = "ref_EA_alt_OA"
            elif ref == oa and alt == ea:
                sign = 1.0; match = "ref_OA_alt_EA"
            else:
                continue
            found[s] = {
                "snp": s, "hg19_pos": int(pos), "ref": ref, "alt": alt,
                "N": int(float(f[4])), "AF_effect_allele": float(f[5]),
                "beta_effect_allele": float(f[7]), "se": float(f[8]),
                "p_effect_allele": float(f[9]), "allele_match": match,
                "beta_EA": sign * float(f[7]), "p_EA": float(f[9]),
                "source": SOURCE,
                "se_assumption": "Effectsize_SD treated as standard error",
            }

out = PROC / "AAAgen_OLR1_31_harmonised_extract.csv"
fields = ["snp", "hg19_pos", "ref", "alt", "N", "AF_effect_allele",
          "beta_effect_allele", "se", "p_effect_allele", "allele_match",
          "beta_EA", "p_EA", "se_assumption", "source"]
with out.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
    w.writeheader()
    for s in inst:
        if s in found:
            w.writerow(found[s])
        else:
            w.writerow({"snp": s, "se_assumption": "Effectsize_SD treated as standard error", "source": SOURCE})

# Signed LD and MR estimates.
ldrows = rd(PROC / "LD_signed_r_31_EUR.csv")
ldorder = list(ldrows[0].keys())[1:]
R = np.array([[float(r[s]) for s in ldorder] for r in ldrows])
idx = {s: i for i, s in enumerate(ldorder)}

def estimate(names, method):
    bx = np.array([float(inst[s]["beta_per_allele"]) for s in names])
    by = np.array([float(found[s]["beta_EA"]) for s in names])
    se = np.array([float(found[s]["se"]) for s in names])
    if method == "IVW":
        w = 1 / se**2
        info = float(np.sum(w * bx * bx))
        b = float(np.sum(w * bx * by) / info)
        se_b = math.sqrt(1 / info)
        cond = None
    else:
        rr = R[np.ix_([idx[s] for s in names], [idx[s] for s in names])]
        omega = np.outer(se, se) * rr
        cond = float(np.linalg.cond(omega))
        inv = np.linalg.inv(omega)
        info = float(bx @ inv @ bx)
        b = float(bx @ inv @ by / info)
        se_b = math.sqrt(1 / info)
    p = float(2 * norm.sf(abs(b / se_b)))
    return {"set": "primary5", "method": method, "n": len(names),
            "beta": b, "se": se_b, "OR": math.exp(b),
            "CI_low": math.exp(b - 1.96 * se_b),
            "CI_high": math.exp(b + 1.96 * se_b), "p": p,
            "omega_condition_number": cond,
            "note": "External outcome; Effectsize_SD as SE; independent outcome dataset; same exposure instrument set"}

compset = BASE / "variants24_correlated_comparison_set.csv"
if not compset.exists():
    compset = PROC / "variants24_correlated_comparison_set.csv"
sets = {"primary5": PRIMARY,
        "comparison24": [r["snp"] for r in rd(compset)]}
results = []
for setname, names in sets.items():
    names = [s for s in names if s in found]
    for method in ["IVW", "GIVW"]:
        if method == "GIVW" and len(names) > 5:
            continue
        r = estimate(names, method)
        r["set"] = setname
        results.append(r)
resout = PROC / "AAAgen_MR_summary.csv"
with resout.open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(results[0]), lineterminator="\n")
    w.writeheader(); w.writerows(results)
print(f"Matched {len(found)}/31 variants; wrote {out} and {resout}")
for r in results:
    print(r)
