#!/usr/bin/env python3
"""Fast reproduction of the v11 OLR1-AAA Mendelian randomization statistics.

Runs from the supplied SNP extracts and the signed LD matrix only. No raw
GWAS/eQTL/VCF download is required.

    python3 reproduce_from_extracts_v11.py

Place the required local extracts in this directory. See the repository instructions.

File names are resolved by trying an ordered list of accepted names, so the
same script works before and after the version-neutral renaming.

Statistics
----------
beta_exposure  reconstructed per assessed allele from the official eQTLGen
               Z-score, per-effect N and empirical assessed-allele frequency:
               b = Z / sqrt(2 f (1-f) (N + Z^2)), F = Z^2
IVW            b = sum(w x y) / sum(w x^2), w = 1 / SE_y^2
               equivalent to the ratio-method fixed-weight IVW
GIVW           Omega_ij = SE_i SE_j r_ij, b = (x' Omega^-1 y)/(x' Omega^-1 x)
sandwich SE    fixed IVW point estimate, Var(b) = (w*x)' Omega (w*x) / (x'Wx)^2
Q_G            (y - b x)' Omega^-1 (y - b x), df = n - 1

GIVW is the unique primary estimator because the five LD-block representatives
remain correlated (maximum |r| = 0.603).
"""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

HERE = Path(__file__).resolve().parent
BASE = HERE.parent if HERE.name == "processed" else HERE
PROC = HERE if HERE.name == "processed" else BASE

PRIMARY = ["rs11053653", "rs11053632", "rs7313061", "rs2896042", "rs7315597"]
ALT_REPS = ["rs2010655", "rs2896042", "rs11053632", "rs7315597", "rs7313061"]
LOWFREQ = "rs11053632"
PALINDROMIC = "rs11053653"
N_EUR = 503
N_ALLELES = 2 * N_EUR


def pick(*names):
    """Return the first accepted file name that exists in PROC."""
    for n in names:
        if (PROC / n).exists():
            return n
    raise FileNotFoundError(f"none of {names} found in {PROC}")


AUDIT = pick("OLR1_31_official_instrument_audit.csv",
             "OLR1_31_official_instrument_audit_v7.csv")
METADATA = pick("LD_31_EUR_metadata.csv")
FINNGEN = pick("finngen_R12_OLR1_31_harmonised.csv")
AAAGEN_IN = pick("AAAgen_OLR1_31_harmonised_extract.csv",
                 "AAAgen_OLR1_31_harmonised_v7.csv",
                 "AAAgen_OLR1_31_harmonised.csv")
LD_R = pick("LD_signed_r_31_EUR.csv")
COMPARISON24 = pick("variants24_correlated_comparison_set.csv",
                    "v6_wald24_comparison_set.csv")
REFERENCE_CHECKS = pick("reference_allele_checks.csv")
# The derived AAAgen deliverable carries allele-neutral ALT column names. It is
# written beside the input extract so that the working copy and the package
# copy each keep exactly one AAAgen file.
if AAAGEN_IN == "AAAgen_OLR1_31_harmonised_extract.csv":
    AAAGEN_OUT = "AAAgen_OLR1_31_harmonised.csv"
elif AAAGEN_IN == "AAAgen_OLR1_31_harmonised.csv":
    AAAGEN_OUT = "AAAgen_OLR1_31_harmonised.csv"      # already normalised in place
else:
    AAAGEN_OUT = "AAAgen_OLR1_31_harmonised_v11.csv"   # working-copy layout


def rd(name):
    with open(PROC / name, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def write(name, rows):
    with open(PROC / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


# ------------------------------------------------------- derived AAAgen deliverable
# AAAgen distributes REF/ALT and treats ALT as the effect allele, so the legacy
# column name "AF_effect_allele" simply restated the allele. The derived v11 copy
# uses allele-neutral names; the legacy extract itself is never modified.
AA_RENAME = {"AF_effect_allele": "AF_ALT",
             "beta_effect_allele": "BETA_ALT",
             "p_effect_allele": "P_ALT"}
aaa_in_rows = rd(AAAGEN_IN)
aaa_v11_rows = [{AA_RENAME.get(k, k): v for k, v in r.items()} for r in aaa_in_rows]
write(AAAGEN_OUT, aaa_v11_rows)
for a, b in zip(aaa_in_rows, aaa_v11_rows):
    for old, new in AA_RENAME.items():
        # Accept an already-normalised input (e.g. the derived deliverable being
        # re-read after a package rename) as well as the legacy column names.
        if old in a:
            assert a[old] == b[new], (a["snp"], old)

inst = {r["snp"]: r for r in rd(AUDIT)}
meta = {r["snp"]: r for r in rd(METADATA)}
fin = {r["snp"]: r for r in rd(FINNGEN) if r["status"] == "included"}
aaa = {r["snp"]: r for r in aaa_v11_rows}
ldrows = rd(LD_R)
order = list(ldrows[0].keys())[1:]
R = np.array([[float(r[s]) for s in order] for r in ldrows])
idx = {s: i for i, s in enumerate(order)}
assert R.shape == (31, 31) and np.isfinite(R).all()
assert np.allclose(R, R.T) and np.allclose(np.diag(R), 1.0)


def components(threshold):
    parent = {s: s for s in order}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i, a in enumerate(order):
        for j, b in enumerate(order):
            if R[i, j] ** 2 >= threshold:
                x, y = find(a), find(b)
                if x != y:
                    parent[y] = x
    groups = {}
    for s in order:
        groups.setdefault(find(s), []).append(s)
    return list(groups.values())


def vectors(names, outcome):
    bx = np.array([float(inst[s]["beta_per_allele"]) for s in names])
    if outcome == "finngen":
        by = np.array([float(fin[s]["beta_EA"]) for s in names])
        se = np.array([float(fin[s]["se_EA"]) for s in names])
    else:
        by = np.array([float(aaa[s]["beta_EA"]) for s in names])
        se = np.array([float(aaa[s]["se"]) for s in names])
    return bx, by, se


def omega(names, outcome, row_zero=()):
    _, _, se = vectors(names, outcome)
    rr = R[np.ix_([idx[s] for s in names], [idx[s] for s in names])].copy()
    for k, s in enumerate(names):
        if s in row_zero:
            rr[k, :] = 0.0
            rr[:, k] = 0.0
            rr[k, k] = 1.0
    return np.outer(se, se) * rr, se


def estimate(names, method="IVW", outcome="finngen", robust_fixed=False, row_zero=()):
    bx, by, se = vectors(names, outcome)
    if method == "IVW" or robust_fixed:
        w = 1 / se ** 2
        info = float(np.sum(w * bx * bx))
        b = float(np.sum(w * bx * by) / info)
        if robust_fixed:
            om, _ = omega(names, outcome, row_zero)
            se_b = math.sqrt(float((bx * w) @ om @ (bx * w)) / info ** 2)
        else:
            se_b = math.sqrt(1 / info)
    else:
        om, _ = omega(names, outcome, row_zero)
        inv = np.linalg.inv(om)
        info = float(bx @ inv @ bx)
        b = float(bx @ inv @ by / info)
        se_b = math.sqrt(1 / info)
    p = float(2 * norm.sf(abs(b / se_b)))
    return {"n": len(names), "beta": b, "se": se_b, "OR": math.exp(b),
            "CI_low": math.exp(b - 1.96 * se_b),
            "CI_high": math.exp(b + 1.96 * se_b), "p": p}


rows = []


def add(outcome, analysis, names, method="IVW", robust_fixed=False, row_zero=(), note=""):
    r = estimate(names, method, outcome, robust_fixed, row_zero)
    r.update({"outcome": outcome, "analysis": analysis, "method": method,
              "robust_fixed_IVW_weights": robust_fixed, "note": note})
    rows.append(r)


add("finngen", "primary_GIVW", PRIMARY, "GIVW", note="Unique primary analysis")
add("finngen", "primary_conventional_IVW", PRIMARY,
    note="Comparison only; assumes independent instruments")
add("finngen", "lower_correlation_alternative_representatives_GIVW", ALT_REPS, "GIVW",
    note="Sensitivity set replacing rs11053653 with rs2010655; reconstructed expression scale")
for drop in PRIMARY:
    add("finngen", f"GIVW_LOO_without_{drop}", [s for s in PRIMARY if s != drop], "GIVW",
        note="Leave-one-representative-out, GIVW")
    add("finngen", f"IVW_LOO_without_{drop}", [s for s in PRIMARY if s != drop],
        note="Leave-one-representative-out, conventional IVW")
all31 = order[:]
comparison24 = [r["snp"] for r in rd(COMPARISON24)]
add("finngen", "all31_conventional_IVW", all31,
    note="Descriptive; correlated instruments, SE not adjusted for LD")
add("finngen", "comparison24_conventional_IVW", comparison24,
    note="Correlated 24-variant comparison set; SE not adjusted for LD")
add("finngen", "primary_fixed_weight_LD_robust_SE", PRIMARY, robust_fixed=True,
    note="Diagnostic; IVW point estimate with signed-LD sandwich SE")
add("finngen", "all31_fixed_weight_LD_robust_SE", all31, robust_fixed=True,
    note="Diagnostic; IVW point estimate with signed-LD sandwich SE")
add("finngen", "comparison24_fixed_weight_LD_robust_SE", comparison24, robust_fixed=True,
    note="Diagnostic; IVW point estimate with signed-LD sandwich SE")
add("finngen", "GIVW_zero_LD_rs11053632", PRIMARY, "GIVW",
    row_zero=(LOWFREQ,),
    note="LD stability: rs11053632 LD row/column set to 0 because that pair rests on 2 allele copies")
add("finngen", "exclude_lowfreq_rs11053632_GIVW", [s for s in PRIMARY if s != LOWFREQ],
    "GIVW", note="Low-frequency sensitivity, GIVW")
add("finngen", "exclude_lowfreq_rs11053632_IVW", [s for s in PRIMARY if s != LOWFREQ],
    note="Low-frequency sensitivity, IVW")
add("finngen", "exclude_lowfreq_and_palindrome_GIVW",
    [s for s in PRIMARY if s not in {LOWFREQ, PALINDROMIC}], "GIVW",
    note="Low-frequency plus palindromic sensitivity, GIVW")
add("finngen", "exclude_lowfreq_and_palindrome_IVW",
    [s for s in PRIMARY if s not in {LOWFREQ, PALINDROMIC}],
    note="Low-frequency plus palindromic sensitivity, IVW")
add("aaagen", "primary_GIVW", PRIMARY, "GIVW",
    note="External outcome; not independent exposure validation")
add("aaagen", "primary_conventional_IVW", PRIMARY, note="External outcome analysis")
add("aaagen", "primary_fixed_weight_LD_robust_SE", PRIMARY, robust_fixed=True,
    note="External outcome; IVW point estimate with signed-LD sandwich SE")
for drop in PRIMARY:
    add("aaagen", f"GIVW_LOO_without_{drop}", [s for s in PRIMARY if s != drop], "GIVW",
        note="External outcome leave-one-representative-out, GIVW")
add("aaagen", "exclude_lowfreq_rs11053632_GIVW", [s for s in PRIMARY if s != LOWFREQ],
    "GIVW", note="External outcome low-frequency sensitivity, GIVW")
add("aaagen", "exclude_lowfreq_rs11053632_IVW", [s for s in PRIMARY if s != LOWFREQ],
    note="External outcome low-frequency sensitivity, IVW")
add("aaagen", "exclude_lowfreq_and_palindrome_GIVW",
    [s for s in PRIMARY if s not in {LOWFREQ, PALINDROMIC}], "GIVW",
    note="External outcome low-frequency plus palindromic sensitivity, GIVW")
add("aaagen", "exclude_lowfreq_and_palindrome_IVW",
    [s for s in PRIMARY if s not in {LOWFREQ, PALINDROMIC}],
    note="External outcome low-frequency plus palindromic sensitivity, IVW")
add("aaagen", "all31_conventional_IVW", all31,
    note="Descriptive; correlated instruments, SE not adjusted for LD")
add("aaagen", "comparison24_conventional_IVW", comparison24,
    note="Correlated 24-variant comparison set; SE not adjusted for LD")
write("v11_MR_summary.csv", rows)

# ------------------------------------------------------ heterogeneity statistics
q_rows = []


def add_q(outcome, setname, names, note=""):
    bx, by, se = vectors(names, outcome)
    om, _ = omega(names, outcome)
    inv = np.linalg.inv(om)
    b_g = float(bx @ inv @ by / (bx @ inv @ bx))
    q = float((by - b_g * bx) @ inv @ (by - b_g * bx))
    q_rows.append({"outcome": outcome, "set": setname, "n_snp": len(names),
                   "Q_type": "covariance-weighted (GIVW)", "Q": q, "df": len(names) - 1,
                   "p": float(chi2.sf(q, len(names) - 1)),
                   "note": "Valid under correlation; uses the GIVW point estimate"})
    w = 1 / se ** 2
    b_i = float(np.sum(w * bx * by) / np.sum(w * bx * bx))
    qc = float(np.sum(w * (by - b_i * bx) ** 2))
    q_rows.append({"outcome": outcome, "set": setname, "n_snp": len(names),
                   "Q_type": "conventional Cochran (assumes independent SNPs)", "Q": qc,
                   "df": len(names) - 1, "p": float(chi2.sf(qc, len(names) - 1)),
                   "note": "Descriptive only; E[Q] != df when instruments are correlated"})


add_q("finngen", "primary (5 representatives)", PRIMARY)
add_q("aaagen", "primary (5 representatives)", PRIMARY)
add_q("finngen", "exclude rs11053632 (4 representatives)",
      [s for s in PRIMARY if s != LOWFREQ])
add_q("aaagen", "exclude rs11053632 (4 representatives)",
      [s for s in PRIMARY if s != LOWFREQ])
write("v11_heterogeneity_Q.csv", q_rows)

# ------------------------------------------------------- LD threshold sensitivity
thr_rows = []
for th in [0.5, 0.3, 0.2, 0.1, 0.05, 0.01]:
    groups = components(th)
    reps = [min(g, key=lambda s: float(inst[s]["p_eqtl"])) for g in groups]
    r = estimate(reps)
    maxr = max([R[idx[a], idx[b]] ** 2 for i, a in enumerate(reps) for b in reps[:i]] or [0])
    thr_rows.append({"threshold": th, "n_blocks": len(groups), "n_reps": len(reps),
                     "max_r2_between_reps": maxr, **r,
                     "representatives": ";".join(reps)})
write("v11_LD_threshold_sensitivity.csv", thr_rows)

# ------------------------------------------------------------- AF cross-check
af_rows = []
for s in PRIMARY:
    f = fin[s]
    af_fin = float(f["af_alt"]) if f["eqtl_EA"] == f["alt"] else 1 - float(f["af_alt"])
    a = aaa[s]
    af_aaa = float(a["AF_ALT"]) if a["alt"] == inst[s]["EA"] else 1 - float(a["AF_ALT"])
    af_rows.append({"snp": s, "eQTLGen_AF_assessed": float(inst[s]["AF_assessed"]),
                    "1000G_EUR_AF_EA": float(meta[s]["AF_EA"]),
                    "FinnGen_AF_EA": af_fin, "AAAgen_AF_EA": af_aaa,
                    "eQTLGen_N": int(inst[s]["N"])})
write("v11_primary_AF_comparison.csv", af_rows)

# ------------------------------------------------- max r2 excluding self (Table VI)
maxr_rows = []
for i, s in enumerate(order):
    v = [R[i, j] ** 2 if j != i else -1.0 for j in range(len(order))]
    m = max(v)
    partners = [order[j] for j in range(len(order)) if j != i and abs(v[j] - m) < 1e-12]
    maxr_rows.append({"snp": s, "max_r2_excluding_self": m, "partner": partners[0],
                      "n_ties": len(partners), "all_partners_at_max": ";".join(partners)})
write("v11_max_r2_excluding_self.csv", maxr_rows)

# ------------------------------------------- 5x5 signed-r matrix and pair detail
mat_rows = []
for a in PRIMARY:
    row = {"SNP": a}
    for b in PRIMARY:
        row[b] = f"{R[idx[a], idx[b]]:.8f}"
    mat_rows.append(row)
write("v11_LD_5rep_signed_r.csv", mat_rows)

# The low-frequency variant is carried by 2 of 1006 alleles in the reference
# panel, so the normal approximation to SE(r) does not apply to pairs that
# involve it: those cells are left empty rather than filled with a number that
# would look like a precise estimate.
pair_rows = []
for i, a in enumerate(PRIMARY):
    for b in PRIMARY[:i]:
        r = R[idx[a], idx[b]]
        rare = LOWFREQ in (a, b)
        pair_rows.append({"snp_i": a, "snp_j": b, "r": r, "r2": r * r,
                          "abs_r": abs(r),
                          "se_r_approx": "" if rare else (1 - r * r) / math.sqrt(N_EUR),
                          "se_r_status": "uninformative (2 of 1006 allele copies; no normal approximation)"
                          if rare else "approximate (1-r^2)/sqrt(n), n=503"})
write("v11_LD_5rep_pairs.csv", pair_rows)

# --------------------------------- 1000G EUR assessed-allele counts (all 31 SNPs)
cnt_rows = []
for s in order:
    af = float(meta[s]["AF_EA"])
    n = af * N_ALLELES
    assert abs(n - round(n)) < 1e-6, (s, n)
    copies = int(round(n))
    cnt_rows.append({"snp": s, "is_primary_representative": s in PRIMARY,
                     "n_eur": N_EUR, "n_alleles_total": N_ALLELES,
                     "n_assessed_allele_copies": copies,
                     "min_carriers_possible": max(1, math.ceil(copies / 2)),
                     "AF_EA": af,
                     "note": "uninformative for LD (<=2 copies)" if copies <= 2 else ""})
write("v11_LD_5rep_allele_counts.csv", cnt_rows)

# ------------------------------------- AAAgen public-summary P reconstruction
# Effectsize_SD is treated as an SE only for this analysis. Reconstructed P values
# are checked against the published P values with an absolute tolerance of 0.005,
# which accommodates rounding in the public beta/SE/P fields.
p_rows = []
for s in order:
    a = aaa[s]
    reported = float(a["P_ALT"])
    calculated = float(2 * norm.sf(abs(float(a["BETA_ALT"]) / float(a["se"]))))
    p_rows.append({"snp": s, "BETA_ALT": float(a["BETA_ALT"]),
                   "SE_from_Effectsize_SD": float(a["se"]), "P_reported": reported,
                   "P_recalculated": calculated, "absolute_difference": abs(calculated - reported),
                   "tolerance": 0.005,
                   "status": "within rounding tolerance" if abs(calculated - reported) < 0.005 else "outside tolerance"})
write("v11_AAAgen_P_reconstruction.csv", p_rows)

# ------------------------------------------ palindromic-SNP orientation audit
# AAAgen REF/ALT are non-effect/effect alleles, not genomic forward-strand alleles.
# The signed LD matrix is oriented to the eQTLGen assessed allele (EA), so the
# audit compares every database on that common orientation.
reference = {r["snp"]: r for r in rd(REFERENCE_CHECKS)}
orientation_rows = []
for s in order:
    ref = reference.get(s, {})
    a = aaa[s]
    f = fin.get(s)
    af_aaa_ea = float(a["AF_ALT"]) if a["alt"] == inst[s]["EA"] else 1 - float(a["AF_ALT"])
    af_fin_ea = float(f["af_alt"]) if f["eqtl_EA"] == f["alt"] else 1 - float(f["af_alt"])
    orientation_rows.append({
        "snp": s,
        "eQTLGen_EA": inst[s]["EA"], "eQTLGen_OA": inst[s]["OA"],
        "genomic_reference_hg19": ref.get("hg19_reference", ""),
        "genomic_reference_GRCh38": ref.get("hg38_reference", ""),
        "FinnGen_reference_GRCh38": f["ref"] if f else "",
        "FinnGen_effect_allele_GRCh38": f["alt"] if f else "",
        "AAAgen_non_effect_allele": a["ref"], "AAAgen_effect_allele": a["alt"],
        "eQTLGen_AF_assessed": float(inst[s]["AF_assessed"]),
        "1000G_EUR_AF_EA": float(meta[s]["AF_EA"]),
        "FinnGen_AF_EA": af_fin_ea, "AAAgen_AF_EA": af_aaa_ea,
        "palindromic_AT_GC": "yes" if {inst[s]["EA"], inst[s]["OA"]} in ({"A", "T"}, {"G", "C"}) else "no",
        "signed_LD_orientation": "eQTLGen assessed-allele dosage",
        "reference_allele_source": ref.get("source", "not applicable")})
write("v11_palindromic_orientation_audit.csv", orientation_rows)

# --------------------------------------------------------------------- assertions
def get(analysis, outcome):
    return next(x for x in rows if x["analysis"] == analysis and x["outcome"] == outcome)


def check(analysis, outcome, expected, tol=1e-8, abs_tol=None):
    r = get(analysis, outcome)
    for k, v in expected.items():
        at = tol if abs_tol is None else abs_tol
        assert math.isclose(float(r[k]), float(v), rel_tol=tol, abs_tol=at), \
            (outcome, analysis, k, r[k], v)


check("primary_GIVW", "finngen", {"OR": 1.0977095537932644, "se": 0.28804545705870066,
                                  "CI_low": 0.6241632597008107, "p": 0.7462033630461411})
check("primary_conventional_IVW", "finngen", {"OR": 1.2479550315391064, "p": 0.3133124042395855})
check("primary_fixed_weight_LD_robust_SE", "finngen",
      {"OR": 1.2479550315391064, "se": 0.3133681751217769, "p": 0.47965584657678784})
check("comparison24_fixed_weight_LD_robust_SE", "finngen",
      {"se": 0.3593370313976384, "p": 0.5268287841306213})
check("all31_fixed_weight_LD_robust_SE", "finngen",
      {"se": 0.3744365466263833, "p": 0.5337720974688546})
check("exclude_lowfreq_rs11053632_GIVW", "finngen",
      {"OR": 1.167098588059824, "p": 0.6699307861803953})
check("GIVW_LOO_without_rs7315597", "finngen",
      {"OR": 1.0698692386183528, "p": 0.8158962540028567})
check("GIVW_LOO_without_rs11053653", "finngen",
      {"OR": 1.2429572645013511, "p": 0.5003753832468387})
check("primary_GIVW", "aaagen", {"OR": 1.0255920135332035, "p": 0.8490640750774557})
# LD-stability and external-outcome rows, asserted to full precision.
check("GIVW_zero_LD_rs11053632", "finngen",
      {"OR": 1.1113225338875354, "se": 0.27757101425189956, "p": 0.703748081572676})
check("primary_fixed_weight_LD_robust_SE", "aaagen",
      {"se": 0.14297219733486483, "p": 0.9726419533214935})
check("exclude_lowfreq_rs11053632_GIVW", "aaagen", {"OR": 1.0143078916066457})
check("exclude_lowfreq_rs11053632_IVW", "aaagen", {"OR": 0.9966894052496561})
check("exclude_lowfreq_and_palindrome_IVW", "finngen", {"OR": 1.5580311343111897})
check("lower_correlation_alternative_representatives_GIVW", "finngen",
      {"beta": 0.15902723470088606, "se": 0.2986611375445459,
       "OR": 1.1723698753888154, "CI_low": 0.6528887087817866,
       "CI_high": 2.1051844000852005, "p": 0.5944025110937011})
check("exclude_lowfreq_and_palindrome_GIVW", "finngen",
      {"beta": 0.41977832662596926, "se": 0.4420447246650481,
       "OR": 1.521624, "CI_low": 0.639781, "CI_high": 3.618957,
       "p": 0.342301}, tol=1e-6)
check("exclude_lowfreq_and_palindrome_IVW", "finngen",
      {"beta": 0.4434229307605638, "se": 0.33792013649825636,
       "OR": 1.558031, "p": 0.189449}, tol=1e-6)
check("exclude_lowfreq_and_palindrome_GIVW", "aaagen",
      {"beta": 0.009363384609211333, "se": 0.18555932338923672,
       "OR": 1.009407, "CI_low": 0.701641, "CI_high": 1.452171,
       "p": 0.959756}, tol=1e-6)
check("exclude_lowfreq_and_palindrome_IVW", "aaagen",
      {"beta": 0.0014743997638907778, "se": 0.1410326066694532,
       "OR": 1.001475, "CI_low": 0.759610, "CI_high": 1.320352,
       "p": 0.991659}, tol=1e-6)

p_audit = {x["snp"]: x for x in p_rows}
assert len(p_rows) == 31
assert all(x["absolute_difference"] < x["tolerance"] for x in p_rows)
assert math.isclose(max(x["absolute_difference"] for x in p_rows), 0.0040594416, rel_tol=1e-8)
assert p_audit["rs2010655"]["snp"] == "rs2010655"

pal = {x["snp"]: x for x in orientation_rows}
assert len([x for x in orientation_rows if x["palindromic_AT_GC"] == "yes"]) == 7
assert pal["rs11053653"]["genomic_reference_hg19"] == "A"
assert pal["rs11053653"]["genomic_reference_GRCh38"] == "A"
assert pal["rs11053653"]["eQTLGen_EA"] == "A"
assert pal["rs11053653"]["FinnGen_reference_GRCh38"] == "A"
assert pal["rs11053653"]["AAAgen_effect_allele"] == "A"
for s in [x["snp"] for x in orientation_rows if x["palindromic_AT_GC"] == "yes"]:
    assert {pal[s]["eQTLGen_EA"], pal[s]["eQTLGen_OA"]} == {
        pal[s]["AAAgen_non_effect_allele"], pal[s]["AAAgen_effect_allele"]}, s
    if pal[s]["AAAgen_effect_allele"] == pal[s]["eQTLGen_EA"]:
        assert math.isclose(float(aaa[s]["beta_EA"]), float(aaa[s]["BETA_ALT"]), abs_tol=1e-12), s
    else:
        assert math.isclose(float(aaa[s]["beta_EA"]), -float(aaa[s]["BETA_ALT"]), abs_tol=1e-12), s
    assert pal[s]["genomic_reference_hg19"] == pal[s]["genomic_reference_GRCh38"], s

q_fin = next(x for x in q_rows if x["outcome"] == "finngen"
             and x["set"].startswith("primary") and x["Q_type"].startswith("covariance"))
q_aaa = next(x for x in q_rows if x["outcome"] == "aaagen"
             and x["set"].startswith("primary") and x["Q_type"].startswith("covariance"))
assert q_fin["df"] == 4 and q_aaa["df"] == 4
assert math.isclose(q_fin["Q"], 1.549387, rel_tol=1e-6), q_fin["Q"]
assert math.isclose(q_aaa["Q"], 2.344646, rel_tol=1e-6), q_aaa["Q"]

m = {x["snp"]: x for x in maxr_rows}
assert math.isclose(m["rs7299320"]["max_r2_excluding_self"], 0.6995, rel_tol=1e-3)
assert m["rs7299320"]["partner"] == "rs7315597"
assert m["rs7313061"]["partner"] == "rs7299320"
assert math.isclose(m["rs7313061"]["max_r2_excluding_self"], 0.3674, rel_tol=1e-3)
assert math.isclose(m["rs11053632"]["max_r2_excluding_self"], 1.0, rel_tol=1e-9)
assert m["rs11053632"]["partner"] == "rs185502955"
assert all(math.isclose(math.sqrt(x["max_r2_excluding_self"]),
                        abs(R[idx[x["snp"]], idx[x["partner"]]]),
                        rel_tol=1e-9) for x in maxr_rows)

c = {x["snp"]: x for x in cnt_rows}
assert c["rs11053632"]["n_assessed_allele_copies"] == 2
assert c["rs185502955"]["n_assessed_allele_copies"] == 2
assert c["rs11053653"]["n_assessed_allele_copies"] == 361
assert c["rs7313061"]["n_assessed_allele_copies"] == 265
assert c["rs2896042"]["n_assessed_allele_copies"] == 231
assert c["rs7315597"]["n_assessed_allele_copies"] == 172
for s in order:
    assert math.isclose(c[s]["AF_EA"], float(meta[s]["AF_EA"]), rel_tol=1e-12)

p5 = {(p["snp_i"], p["snp_j"]): p for p in pair_rows}
assert len(p5) == 10
assert math.isclose(abs(p5[("rs7313061", "rs11053653")]["r"]), 0.6031, rel_tol=1e-3)
rare_pairs = [p for p in pair_rows if "rs11053632" in (p["snp_i"], p["snp_j"])]
common_pairs = [p for p in pair_rows if "rs11053632" not in (p["snp_i"], p["snp_j"])]
assert len(rare_pairs) == 4 and len(common_pairs) == 6
assert all(p["se_r_approx"] == "" for p in rare_pairs)
assert all(p["se_r_approx"] != "" for p in common_pairs)
assert all(abs(p["r"]) < 0.1 for p in rare_pairs)
assert all(abs(p["r"]) >= 0.27 for p in common_pairs)
assert max(abs(p["r"]) for p in common_pairs) > 0.60

print(f"Wrote {len(rows)} MR rows, {len(q_rows)} Q rows, {len(thr_rows)} threshold rows, "
      f"{len(af_rows)} AF rows, {len(maxr_rows)} max-r2 rows, {len(pair_rows)} LD pairs, "
      f"{len(cnt_rows)} allele-count rows, {len(p_rows)} AAAgen P-audit rows, "
      f"{len(orientation_rows)} orientation-audit rows, {AAAGEN_OUT}")
for r in rows:
    print(f"{r['outcome']:8s} {r['analysis']:46s} OR={r['OR']:.4f} "
          f"({r['CI_low']:.4f}-{r['CI_high']:.4f}) p={r['p']:.4g}")
for q in q_rows:
    print(f"Q  {q['outcome']:8s} {q['set']:34s} {q['Q_type']:44s} "
          f"Q={q['Q']:.3f} df={q['df']} p={q['p']:.4g}")
