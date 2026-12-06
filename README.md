# Proteomic Signatures of Commercial Meal Consumption and Chronic Disease

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24887092.svg)](https://doi.org/10.5281/zenodo.24887092)

Analysis code for *"Proteomic signatures of commercial meal consumption are associated with the risk of multiple chronic diseases"*.

## Overview

This repository contains the R and Python scripts used to derive the commercial meal score from UK Biobank Oxford WebQ 24-hour dietary recalls, evaluate prospective associations with 51 incident diseases, profile plasma proteomic signatures (Olink Explore 3072), perform proteome-wide mediation, two-sample *cis*-Mendelian randomization, Bayesian colocalization, hepatocyte virtual knockouts, age- and sex-stratified DE-SWAN analyses, and develop and internally validate the 27-protein commercial meal-associated protein panel (CMPP).

## Repository structure

| Script | Description | Manuscript section |
|---|---|---|
| `config/paths.R` | Configurable input/output paths and shared covariate definitions | All R scripts |
| `R/01_diet_score_and_bmi.R` | Commercial meal score derivation, baseline BMI regression, and imaging-visit BMI spline model | Figure 1, Figure S1 |
| `R/02_incident_disease_cox.R` | Attained-age Cox models (M0–M3), splines, cumulative incidence, weight/BMI sensitivities, and PH tests | Figure 2, Figures S2–S3 |
| `R/03_pwas_and_modules.R` | 2,920-protein PWAS, Ward clustering modules, silhouette/ARI stability, and temporal sensitivity | Figure 3, Figure S4 |
| `python/03b_module_enrichment.py` | Human Protein Atlas tissue/single-cell/blood enrichment and 5,000 BMI-matched permutations | Figure 3, Figure S4 |
| `R/04_mediation_analysis.R` | Proteome-wide joint-significance mediation, 5-fold core stability, HDMT, and permutations | Figure 4, Figure S5 |
| `python/05a_two_sample_mr.py` | UKB-PPP *cis*-pQTL to FinnGen R12 harmonization and Wald-ratio Mendelian randomization | Figure 5A–B, Figure S6 |
| `R/05_colocalization.R` | Regional Bayesian colocalization (`coloc.abf`, `p12 = 1e-5` and `1e-6`) | Figure 5A–B |
| `R/06_hepatocyte_virtual_ko.R` | Cross-cohort hepatocyte `scTenifoldKnk` virtual knockouts and `fgsea` enrichment | Figure 5C–E, Figure S6 |
| `python/07a_deswan_sliding_window.py` | DE-SWAN sliding-window age and sex analyses and equal-*n* resampling | Figure 6, Figures S7–S8 |
| `R/07_deswan_enrichment_and_cox.R` | Peak-specific pathway enrichment (`clusterProfiler`) and prospective disease Cox models | Figure 6, Figure S8 |
| `R/08_cmpp_prediction.R` | Nested 5-fold CV CMPP selection, ridge Cox, paired ΔC tests, and IPCW 10-year ROC/Brier | Figure 7A–B, D–E, Figure S9 |
| `R/09_prediagnostic_trajectories.R` | Matched case–control prediagnostic CMPP scores, 4-window IUT, and ≥10-year tests | Figure 7C, Figure S10 |

## Software environment

Analyses were performed in **R (v.4.5.3)** and **Python (v.3.14.4)**.

- **R packages**: `data.table`, `survival` (v.3.8-6), `glmnet` (v.5.0), `sandwich`, `splines`, `cluster`, `mclust`, `HDMT` (v.1.0.5), `coloc` (v.5.2.3), `scTenifoldKnk` (v.2.0.0), `scTenifoldNet`, `fgsea` (v.1.36.2), `clusterProfiler` (v.4.18.4), `org.Hs.eg.db`, `ReactomePA`, `Matrix`.
- **Python packages**: `numpy`, `pandas`, `scipy`.

## Usage

Set `CMPP_DATA_DIR` and `CMPP_OUT_DIR` to point to local directories containing the approved UK Biobank extracts and public summary statistics (defaults: `./data` and `./results`):

```bash
export CMPP_DATA_DIR=/path/to/data
export CMPP_OUT_DIR=/path/to/results
Rscript R/01_diet_score_and_bmi.R
```

## Data availability

Individual-level UK Biobank data cannot be redistributed publicly and are available to approved researchers through the UK Biobank access procedure (Application Number 784989; https://www.ukbiobank.ac.uk). Public summary statistics and single-cell liver references are available from UKB-PPP (Synapse: `syn51364943`), FinnGen Release 12 (https://www.finngen.fi/en/access_results), GEO (`GSE115469`, `GSE185477`, `GSE243977`, `GSE210077`), Zenodo (`21821264`), and CZ CELLxGENE (Tabula Sapiens v2).

## License

Released under the MIT License. See [LICENSE](LICENSE).
