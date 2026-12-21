Limited Genetic Evidence for a Causal Role of OLR1 Expression in Abdominal Aortic Aneurysm
Revision 1 contains the analyses used in the revised manuscript. Start with the analysis guide or open the 37-row results table. The v11 prefix identifies the statistical files retained for this revision.

Research question and findings
We assessed whether genetically predicted whole-blood expression of OLR1, which encodes LOX-1, was associated with the odds of abdominal aortic aneurysm (AAA). We also examined how correlation among genetic instruments affected the precision of Mendelian randomization (MR) estimates.

Outcome dataset	Analysis	Variants	Odds ratio (95% CI)	P value
FinnGen Release 12	Primary GIVW	5	1.10 (0.62–1.93)	0.746
AAAgen 2023	External outcome GIVW	5	1.03 (0.79–1.33)	0.849
Odds ratios are per one-unit increase in genetically predicted OLR1 expression on the reconstructed eQTLGen normalized expression scale. Both analyses used the same exposure instruments. Neither showed a robust association after adjustment for linkage disequilibrium (LD). The confidence intervals remain compatible with clinically meaningful effects. The results do not establish mediation or support prioritizing LOX-1 as an AAA treatment target on the basis of whole-blood genetics alone.

Analysis design
We reconstructed exposure effects for 31 whole-blood OLR1 cis-eQTLs using eQTLGen Z-scores, variant-specific sample sizes and assessed-allele frequencies.
We estimated signed pairwise LD from 503 European reference participants in the 1000 Genomes Project phase 3 panel. Single-linkage clustering at r² ≥ 0.5 yielded five components. We selected one representative per component.
The representatives remained correlated (maximum absolute r = 0.603). Generalized inverse-variance weighting (GIVW) incorporated signed LD in the outcome covariance matrix.
Sensitivity analyses examined allele orientation, uncertainty in reference LD for a low-frequency variant, alternative instrument sets and exclusion of individual representatives. The 24-variant comparison excluded seven palindromic variants and retained residual LD.
Why the LD adjustment matters. In FinnGen, keeping all 31 variants and the conventional IVW weights fixed left the odds ratio at 1.26. Accounting for correlation increased the standard error of the log odds ratio from 0.091 to 0.374 and changed the P value from 0.010 to 0.534. This comparison illustrates the impact of the independence assumption.

The European LD panel is an approximation for the multi-ancestry AAAgen dataset. GIVW treats the estimated LD matrix as known. The revised manuscript uses IL6R rs2228145 only as an outcome check. This directory focuses on the OLR1 analyses.

Files and reproducibility
Resource	Contents
Results and heterogeneity statistics	Aggregate estimates and diagnostic analyses
Signed r and r²	Two 31 × 31 LD matrices
MR analysis and figure generation	Python scripts for estimates and four figures
Required filenames and column definitions	Specifications for six local CSV inputs
Verification script, tested versions and checksums	Numerical checks, software environment and file integrity
Six local input files are required for numerical reproduction. The public folder includes the aggregate results and LD matrices. It omits the six harmonized input extracts and individual-level genotypes. Obtain or prepare the inputs under the applicable source data terms. Place all six CSVs together in one local directory.

From the repository root, run the following commands in a Python environment. Replace the example path with the directory containing the six CSVs.

cd revision-1
python -m pip install -r requirements.txt
python verify.py "/path/to/local/processed"
The verifier runs the analysis in a temporary directory, compares the 37 MR rows with the archived estimates and checks the number, width and resolution of the four TIFF files. It uses the supplied LD matrix. It does not download source datasets, reconstruct the inputs from raw data or check every figure label.

Data sources
eQTLGen — whole-blood cis-eQTL summary statistics.
FinnGen Release 12 — AAA endpoint I9_ABAORTANEUR, 4,439 cases and 463,106 controls.
AAAgen 2023 — external AAA outcome, 39,221 cases and 1,086,107 controls.
1000 Genomes Project — phase 3 European LD reference panel.
GTEx v8 — descriptive arterial eQTL comparisons.
Historical analyses and known issues
The top-level scripts and results directories preserve earlier work. The original API clumping step failed and returned an unpruned variant list. Earlier results used different exposure scaling and assumptions about instrument independence. Use the estimates in revision-1 for the revised manuscript.

The historical script scripts/12_download_and_extract.py selected the largest P value when identifying a lead variant. The smallest P value identifies the most statistically significant variant. The Revision 1 verification workflow does not run that script. Historical filenames referring to mediation do not establish a mediated effect.

AI-assisted development
WorkBuddy (Tencent) assisted with code development and debugging. ChatGPT (OpenAI) assisted with methodological review, numerical checks, figure code, verification procedures and documentation. The author is responsible for reviewing the code and interpreting the results.

Citation and license
Wei W. Limited Genetic Evidence for a Causal Role of OLR1 Expression in Abdominal Aortic Aneurysm. Revised manuscript.

When citing the software, include the repository URL and the commit identifier or release tag used.

The repository code is provided under the MIT License. Third-party data remain subject to their respective providers’ terms.

Contact
Wei Wei, MMed
Department of General Surgery, Chengdu Fifth People's Hospital, Chengdu, China
DavidBlack0625@outlook.com

