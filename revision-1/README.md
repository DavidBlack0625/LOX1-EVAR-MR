# Limited Genetic Evidence for a Causal Role of OLR1 Expression in Abdominal Aortic Aneurysm

This directory contains the OLR1 analysis used in the revised manuscript. The prefix `v11` identifies the statistical snapshot retained for the revision. Use this directory for the revised results. Older analyses elsewhere in the repository may use different instruments or assumptions.

## Scope and local inputs

This public snapshot includes Python code, 37 aggregate MR estimates, heterogeneity results and two aggregate LD matrices. No individual genotypes or source GWAS/eQTL extracts are bundled. This is not a standalone data archive.

For a full numerical check use six locally obtained, harmonised CSV files with the names in [required-inputs.txt](required-inputs.txt) and the headers in [input-columns.txt](input-columns.txt). If you already have the complete analysis package, point the command below to its v11_data/processed directory. The check uses the published signed LD matrix. It runs the analysis and figure scripts in a temporary directory and tests the 37 estimates against the snapshot and the four TIFFs for output dimensions and resolution. It does not recreate the inputs from raw data.

```bash
python -m pip install -r requirements.txt
python verify.py "/path/to/v11_data/processed"
```

The local extracts are prepared from [eQTLGen](https://www.eqtlgen.org/cis-eqtls.html), [FinnGen R12](https://r12.finngen.fi/), [AAAgen](https://www.ebi.ac.uk/gwas/studies/GCST90432152), reference alleles and 1000 Genomes phase 3 EUR. The 24-variant set omits seven palindromic variants. Source providers' conditions apply. Additional scripts in v11_data/processed document parts of the raw-data workflow and require further inputs and dependencies. They are not an automated raw-data pipeline.

## Interpretation

The primary estimate uses five representatives and a signed LD covariance matrix. FinnGen GIVW OR 1.10 (95% CI 0.62–1.93), P = 0.746. AAAgen GIVW OR 1.03 (0.79–1.33), P = 0.849. Instrument correlation limits the interpretation of conventional IVW confidence intervals. The analysis does not establish causality, mediation or a drug target.

## Files and provenance

The first five supplemental tables cover variant characteristics, orientation, LD, MR sensitivity, and variant comparisons, respectively. The primary numerical output is `v11_data/processed/v11_MR_summary.csv`. Supplemental Table III is accompanied by the full signed and squared matrices in that directory. This code focuses on OLR1. It does not independently reconstruct every comparison cited in the paper, including the IL6R outcome check.

Data sources include eQTLGen, FinnGen R12, AAAgen 2023 (GCST90432152), GTEx v8 and 1000 Genomes phase 3 EUR. Source data remain subject to the original providers' terms. The accompanying files do not grant additional redistribution rights. Large raw files are excluded. Rebuilding the original LD matrix requires the indexed genotype file and panel. The automated check covers the extract-based workflow only.

## AI assistance

WorkBuddy (Tencent) assisted with analysis code and debugging. ChatGPT (OpenAI) assisted with methodological review, numerical checks, figure code, testing and documentation. The author is responsible for reviewing the code and interpreting the results.
