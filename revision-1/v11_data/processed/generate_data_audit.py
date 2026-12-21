#!/usr/bin/env python3
"""Build the v11 long-format, machine-readable data audit table."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent if HERE.name == "processed" else HERE
PROC = HERE if HERE.name == "processed" else BASE
OUT = BASE / "data_audit.csv"
FIELDS = ["section", "snp", "item", "value", "se", "ci_low", "ci_high",
          "p", "N", "AF_assessed", "note"]
UNIT = "per one-unit increase in genetically predicted OLR1 expression on the reconstructed eQTLGen normalized scale"
rows = []

with (PROC / "OLR1_31_official_instrument_audit.csv").open(newline="", encoding="utf-8-sig") as fh:
    for r in csv.DictReader(fh):
        rows.append({"section": "instrument", "snp": r["snp"],
                     "item": "OLR1_exposure_beta_per_assessed_allele",
                     "value": r["beta_per_allele"], "se": r["se_per_allele"],
                     "p": r["p_eqtl"], "N": r["N"], "AF_assessed": r["AF_assessed"],
                     "note": "eQTLGen official SMR reconstruction; F=Z^2 on the reconstructed scale"})

with (PROC / "v11_MR_summary.csv").open(newline="", encoding="utf-8-sig") as fh:
    for r in csv.DictReader(fh):
        note = f"{r['outcome']} {r['analysis']}; {r['method']}; {UNIT}"
        if r.get("note"):
            note += "; " + r["note"]
        rows.append({"section": "MR", "snp": "", "item": r["analysis"],
                     "value": r["beta"], "se": r["se"], "ci_low": r["CI_low"],
                     "ci_high": r["CI_high"], "p": r["p"], "note": note})

with (PROC / "v11_AAAgen_P_reconstruction.csv").open(newline="", encoding="utf-8-sig") as fh:
    for r in csv.DictReader(fh):
        rows.append({"section": "AAAgen_P_reconstruction", "snp": r["snp"],
                     "item": "P_recalculated_from_BETA_ALT_and_Effectsize_SD",
                     "value": r["P_recalculated"], "se": r["SE_from_Effectsize_SD"],
                     "p": r["P_reported"],
                     "note": f"absolute difference={r['absolute_difference']}; tolerance={r['tolerance']}; {r['status']}"})

with (PROC / "v11_palindromic_orientation_audit.csv").open(newline="", encoding="utf-8-sig") as fh:
    for r in csv.DictReader(fh):
        if r["palindromic_AT_GC"] != "yes":
            continue
        rows.append({"section": "allele_orientation", "snp": r["snp"],
                     "item": "palindromic_reference_and_effect_allele_audit",
                     "value": r["eQTLGen_EA"], "AF_assessed": r["eQTLGen_AF_assessed"],
                     "note": (f"hg19_ref={r['genomic_reference_hg19']}; GRCh38_ref={r['genomic_reference_GRCh38']}; "
                              f"FinnGen={r['FinnGen_reference_GRCh38']}/{r['FinnGen_effect_allele_GRCh38']}; "
                              f"AAAgen_non_effect/effect={r['AAAgen_non_effect_allele']}/{r['AAAgen_effect_allele']}; "
                              f"AF_1000G={r['1000G_EUR_AF_EA']}; AF_FinnGen={r['FinnGen_AF_EA']}; AF_AAAgen={r['AAAgen_AF_EA']}; "
                              f"LD={r['signed_LD_orientation']}")})

with OUT.open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=FIELDS, lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
print(f"Wrote {len(rows)} rows to {OUT}")
