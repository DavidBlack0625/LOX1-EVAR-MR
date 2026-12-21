#!/usr/bin/env python3
"""Rebuild the 31 x 31 signed EUR LD matrix from 1000 Genomes Phase 3.

Reference VCF (hg19/GRCh37), chromosome 12:
https://hgdownload.soe.ucsc.edu/gbdb/hg19/1000Genomes/phase3/ALL.chr12.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz

Sample panel:
https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel

Dependencies: Python 3.13, numpy, pysam. The VCF must be bgzipped and indexed.
Dosage is the count of the eQTLGen assessed allele. Pairwise correlations use
all EUR samples with non-missing genotypes for both variants; no imputation is
performed. The output order follows --metadata.
"""
import argparse
import csv
from pathlib import Path
import numpy as np
import pysam


def read_panel(path):
    eur = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("group") == "EUR":
                eur.append(r["sample"])
    return eur


def read_metadata(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True, help="Indexed 1000G phase 3 hg19 chromosome 12 VCF")
    ap.add_argument("--panel", required=True, help="1000 Genomes integrated call sample panel")
    ap.add_argument("--metadata", required=True, help="CSV with snp,hg19_pos,EA,OA")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    meta = read_metadata(args.metadata)
    bypos = {int(r["hg19_pos"]): r for r in meta}
    eur = read_panel(args.panel)
    if len(eur) != 503:
        raise ValueError(f"Expected 503 EUR samples, found {len(eur)}")
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    vf = pysam.VariantFile(args.vcf)
    missing = set(eur) - set(vf.header.samples)
    if missing:
        raise ValueError(f"{len(missing)} EUR samples absent from VCF header")
    sample_idx = [vf.header.samples.index(s) for s in eur]
    lo, hi = min(bypos), max(bypos)
    genotypes = {}
    found = {}
    for rec in vf.fetch("12", lo, hi + 1):
        if rec.pos not in bypos:
            continue
        m = bypos[rec.pos]
        ea, oa = m["EA"], m["OA"]
        if ea not in rec.alleles or oa not in rec.alleles:
            raise ValueError(f"Allele mismatch at {m['snp']}: {rec.alleles} vs {ea}/{oa}")
        ea_i = rec.alleles.index(ea)
        row = np.full(len(eur), np.nan, dtype=float)
        for j, si in enumerate(sample_idx):
            call = rec.samples[si].get("GT")
            if call is None or any(a is None for a in call):
                continue
            row[j] = sum(a == ea_i for a in call)
        genotypes[m["snp"]] = row
        found[m["snp"]] = rec
    absent = [r["snp"] for r in meta if r["snp"] not in genotypes]
    if absent:
        raise ValueError(f"Variants not found in VCF: {absent}")

    order = [r["snp"] for r in meta]
    G = np.vstack([genotypes[s] for s in order])
    R = np.eye(len(order), dtype=float)
    for i in range(len(order)):
        for j in range(i):
            ok = np.isfinite(G[i]) & np.isfinite(G[j])
            x, y = G[i, ok], G[j, ok]
            if len(x) < 50 or np.std(x) == 0 or np.std(y) == 0:
                raise ValueError(f"Insufficient variation for {order[i]} / {order[j]}")
            R[i, j] = R[j, i] = float(np.corrcoef(x, y)[0, 1])

    for name, mat in [("LD_signed_r_31_EUR.csv", R), ("LD_r2_31_EUR.csv", R ** 2)]:
        with open(outdir / name, "w", newline="") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(["snp"] + order)
            for s, row in zip(order, mat):
                w.writerow([s] + [f"{v:.8f}" for v in row])

    with open(outdir / "LD_31_EUR_metadata.csv", "w", newline="") as fh:
        fields = ["snp", "hg19_pos", "vcf_alleles", "EA", "OA", "n_eur", "AF_EA"]
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in meta:
            s = r["snp"]
            g = genotypes[s]
            w.writerow({"snp": s, "hg19_pos": r["hg19_pos"],
                        "vcf_alleles": "/".join(found[s].alleles), "EA": r["EA"],
                        "OA": r["OA"], "n_eur": len(eur),
                        "AF_EA": float(np.nanmean(g) / 2)})
    print(f"Wrote signed LD and r2 for {len(order)} variants using {len(eur)} EUR samples")


if __name__ == "__main__":
    main()
