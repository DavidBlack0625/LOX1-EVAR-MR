# OLR1-EVAR-MR: Mendelian Randomization Analysis of OLR1 and Abdominal Aortic Aneurysm

## Overview

The study includes IL6R as a positive control and CRP as a secondary comparison. Neither is analysed as a mediator of the OLR1 effect.

## Study Design

- **Exposure**: OLR1 (LOX-1) cis-eQTLs from eQTLGen (whole blood, n=31,684) and GTEx v8 (Artery_Tibial, Artery_Coronary)
- **Outcome**: Abdominal aortic aneurysm (FinnGen R12, I9_ABAORTANEUR, 4,439 cases / 463,106 controls)
- **Comparison analyses**: IL6R was included as a positive control and CRP as a secondary comparison; neither was analysed as a mediator of the OLR1 effect.
- **Methods**: Two-sample MR (IVW, MR-Egger, weighted median, simple mode, weighted mode), coloc.abf, two-step trans-eQTL screen to test genetic overlap between OLR1 instruments and IL6R/CRP

## Instrument selection

OLR1 cis-eQTLs (within ±1 Mb of ENSG00000173391) were selected at p<1×10⁻⁵. All 31 retained variants were located on chromosome 12 within a 52.8 kb interval and were carried forward for analysis; 24 remained after harmonisation with the outcome. Nine of the 31 reached conventional genome-wide significance (p<5×10⁻⁸).

The original API-based clumping step failed and the fallback returned the unpruned list. Pairwise linkage disequilibrium was therefore computed against 1000 Genomes phase 3 EUR. The 31 variants resolved into six LD blocks. The revised primary analysis used one representative per block with outcome data (five variants).

## Effect-size scale

eQTLGen distributes **Z-scores**, not beta coefficients with standard errors. The Z-score was therefore used as the effect estimate with the standard error set to 1, a convention in eQTL-based MR; primary estimates are expressed **per 1-unit increase in the OLR1 eQTL Z-score**. To aid interpretation, per-standard-deviation effect sizes were approximated as

$$\beta_{\text{per SD}} = \frac{Z}{\sqrt{2p(1-p)N}}, \quad N = 31{,}684$$

using 1000 Genomes allele frequencies; 23 of the 24 harmonised variants could be rescaled (rs2896042 is tri-allelic and lacks allele-frequency data).

## Key findings

| Analysis | Result |
|---|---|
| Revised primary OLR1 → AAA IVW, 5 LD-block representatives | OR 1.0031 (95% CI 0.9983–1.0078), p=0.203 |
| Original 24 correlated variants | OR 1.0023 (95% CI 1.0003–1.0043), p=0.022; SE underestimated by correlated instruments |
| Genome-wide significant variants only | OR 1.0014 (95% CI 0.9986–1.0043), p=0.321 |
| Colocalization | PP.H4 0.011–0.017; PP.H1 dominant (0.754–0.988); no shared causal variant |
| IL6R → AAA positive control | OR 0.722 (95% CI 0.680–0.767), p=2.96×10⁻²⁶; per-Ala358-allele OR 0.86 |
| CRP → AAA | OR 0.968 (95% CI 0.864–1.085), p=0.580 |


## Repository Structure

```
LOX1-EVAR-MR/
├── scripts/                          # Analysis scripts
│   ├── 03_run_mr.R                   # GTEx MR analysis (R)
│   ├── 04_mr_eqtlgen.R               # eQTLGen MR analysis (R)
│   ├── 05_prepare_coloc_data.py      # Colocalization data preparation
│   ├── 06_coloc_analysis.R           # Colocalization analysis (R)
│   ├── 12_download_and_extract.py    # FinnGen download + SNP extraction
│   ├── 13_mediation_mr_final.py      # Legacy comparison-analysis script
│   ├── 14_generate_report.py         # HTML report generation
│   ├── 17_download_trans_eqtl.py     # Step 1 eQTLGen trans-eQTL
│   ├── 26_fix_pvalue_precision.py    # P-value precision fix
│   ├── 29_final_data_audit.py        # Data completeness audit
│   ├── 33_convert_figures.py         # High-DPI figure conversion
│   └── 34_render_mediation_forest.py # Legacy comparison forest plot
├── data/                             # Data files (not included - see sources)
│   ├── exposure/                     # eQTL exposure data
│   ├── outcome/                      # FinnGen AAA GWAS
│   └── mediators/                    # CRP/IL6R instruments
├── results/
│   ├── tables/                       # Result CSV files
│   └── figures_highres/              # 300 DPI figures (TIFF/PDF/PNG)
└── README.md
```

> Legacy filenames are retained for reproducibility. These scripts do not establish mediation; IL6R and CRP are presented only as comparison analyses in the revised manuscript.

## Data Sources

| Data | Source | Access |
|------|--------|--------|
| OLR1 eQTL (blood) | eQTLGen (n=31,684) | https://www.eqtlgen.org/ |
| OLR1 eQTL (artery) | GTEx v8 | https://gtexportal.org/ |
| AAA GWAS | FinnGen R12 | https://r12.finngen.fi/ |
| CRP variants | Wensley F, et al. BMJ. 2011;342:d548 (4 CRP variants) | See reference 13 in manuscript |
| IL6R variant | rs2228145 (Asp358Ala); Harrison SC, et al. Eur Heart J. 2013;34(48):3707-3716 | See references 22–24 in manuscript |
| trans-eQTL | eQTLGen trans-eQTL | https://www.eqtlgen.org/trans-eqtls.html |

## Software Requirements

- Python 3.10+ (pandas, numpy, scipy, Pillow)
- R 4.3+ (TwoSampleMR, coloc, data.table, ggplot2)
- No special hardware required

## Reproducing Results

1. Download the FinnGen R12 AAA GWAS from `https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_I9_ABAORTANEUR.gz`
2. Download eQTLGen OLR1 cis-eQTLs from `https://www.eqtlgen.org/cis-eqtls.html`
3. Run scripts in numerical order (03 → 04 → 05 → 06 → … → 34)

## Known issues

- `12_download_and_extract.py` selects the lead SNP with `max(..., key=pval)`, which returns the *least* significant variant; this should be `min`. This bug affects script 12. Separately, the original script 04 analysis used correlated instruments and has been superseded by the revised LD-block analysis.
- Files in `results/tables/` preserve the original pre-revision analyses, including the correlated 24-variant MR. They are retained for provenance and are not the revised primary results. The revised LD-block analyses are reported in Supplemental Tables VII and VIII of the revised manuscript.

## Citation

If you use this code, please cite:

Wei W. Limited Genetic Support for OLR1 (LOX-1) as a Causal Target for Abdominal Aortic Aneurysm: A Mendelian Randomization and Colocalization Study. *Journal of Vascular Surgery: Vascular Science*, 2026. (Revised manuscript under review)

## License

MIT License

## Contact

Wei Wei (魏巍) — Department of General Surgery, Chengdu Fifth People's Hospital, China
Email: DavidBlack0625@outlook.com
