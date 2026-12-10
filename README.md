# Drug-use Mendelian randomization of adverse drug reactions

Analysis code for the study *"A Mendelian randomization of commonly prescribed drugs identifies candidate adverse reactions to inflammatory bowel disease medication and analgesics"*.

The study tests genetic liability to 21 commonly prescribed drugs against 16 adverse drug reaction (ADR) outcomes in UK Biobank. Findings are then replicated with drug-class exposures in FinnGen R12 and BioBank Japan. Exposure and outcome GWAS are always taken from the same cohort; no exposure from one biobank is combined with an outcome from another.

## Requirements

- R ≥ 4.3 (analyses were run in R 4.6)
- R packages: TwoSampleMR, ieugwasr, MRPRESSO, MendelianRandomization, MVMR, mr.raps (MRC-IEU R-universe), coloc, susieR, data.table, ggplot2, patchwork, ggrepel, openxlsx, officer, png, ragg. Run `00_install.R` once to install them.
- An OpenGWAS API token (free from https://api.opengwas.io). Add it to `~/.Renviron` as `OPENGWAS_JWT=...` and restart R.
- Python 3 with `synapseclient`, only for `download_ukbppp.py` (UKB-PPP protein GWAS).
  
All scripts are run from the project folder "zainabbio/MR_ADR_pipeline". Intermediate results are cached, so an interrupted script can be re-run and will resume.

## Data

All analyses use publicly available GWAS summary statistics:

| Source | Use | Access |
|---|---|---|
| UK Biobank (MRC-IEU pipeline) | Medication-use exposures, ADR outcomes, LDL cholesterol, NMR metabolites, air pollution | IEU OpenGWAS |
| FinnGen R12 | Drug-purchase exposures and register-based outcomes | FinnGen public data release |
| BioBank Japan | Medication-use GWAS (ATC classes) and disease outcomes | NBDC Human Database (hum0197); OpenGWAS |
| UKB-PPP | cis-pQTLs for ACE, PCSK9 and GDF15 | Synapse syn51364943 |
| FAERS and FDA drug labels | Pharmacovigilance triangulation | openFDA API |

No individual-level data are used or distributed.

## Running order

| Step | Script | Purpose | Paper output |
|---|---|---|---|
| 0 | `00_install.R` | Install packages | |
| 1 | `screen_ukb_drugs.R` | Screen 149 UK Biobank medication-use GWAS for ≥ 5 instruments | Table S1 |
| 2 | `MR_UKB_drug_ADR.R` | Discovery MR, UK Biobank (21 drugs × 16 ADRs), scale conversion to log-odds | Table S2 |
| 3 | `MR_UKB_figures.R` | Discovery figures | Figure 2, Figure S1 |
| 4 | `MR_UKB_MVMR.R` | Indication-adjusted MVMR, UK Biobank | Table S6, Figure S2 |
| 5 | `MR_FinnGen_drug_ADR.R` | FinnGen R12 drug-class analysis | Table S3 |
| 6 | `MR_BBJ_drug_ADR.R` | BioBank Japan drug-class analysis | Table S4 |
| 7 | `MR_three_cohort.R` | Replication and three-cohort meta-analysis | Table 1, Figure 3, Table S5 |
| 8 | `MR_final_MVMR.R` | Lifestyle-adjusted MVMR (UK Biobank) and indication-adjusted MVMR (FinnGen) | Table 3, Table S7 |
| 9 | `MR_UKB_drug_target.R`, `MR_drug_target_expanded.R` | Drug-target MR with positive controls, colocalisation and BBJ replication | Figures 4–5, Table 2, Table S8 |
| 10 | `MR_metabolite_signature.R` | NMR metabolic signature of HMGCR vs PCSK9 and LDLR | Figure 6, Table S9 |
| 11 | `R1_reverse_MR.R` | Reverse MR | Figure S3, Table S10 |
| 12 | `R2_negative_controls.R` | Negative-control outcomes | Figure S4, Table S11 |
| 13 | `R3_power.R` | Power and minimum detectable OR | Figure S15, Table S12 |
| 14 | `R4_loo_single_snp.R` | Leave-one-out and single-SNP analyses | Figure S5, Table S13 |
| 15 | `R5_pharmacovigilance_FAERS.R` | FAERS reporting odds ratios and FDA label check | Figure S6, Table S14 |
| 16 | `R5b_FAERS_within_indication.R` | Within-indication (active-comparator) FAERS analysis | Table S15 |
| 17 | `download_ukbppp.py`, `R6_protein_pQTL_MR.R`, `R6_figure_fix.R` | Protein-level drug-target MR | Figure S8, Table S16 |
| 18 | `R7_coloc_susie_HMGCR.R` | SuSiE fine-mapping and colocalisation at HMGCR | Figure S7, Table S17 |
| 19 | `R8_sex_stratified.R` | Search for sex-specific outcome GWAS | |
| 20 | `R9_PheWAS_drug_targets.R`, `R9_figure_fix.R` | PheWAS of drug-target variants | Figure S9, Table S18 |
| 21 | `R10_UKB_extension.R` | Drugs without a FinnGen counterpart; residential air pollution | Figure S10, Table S19 |
| 22 | `R11_weak_instrument_overlap.R` | F-statistics, overlap bias, MR-RAPS and dIVW | Figure S11, Table S20 |
| 23 | `R11b_validate_RAPS.R` | Validation of MR-RAPS and dIVW in real data and simulation | Table S21 |
| 24 | `R12_pathway_enrichment.R` | Pathway enrichment of the instruments | Figures S12–S13, Table S22 |
| 25 | `R12b_MHC_check.R` | Candidate estimates with and without MHC instruments | Table S23 |
| 26 | `R13_pharmacogene_BBJ.R` | Pharmacogene variants (FinnGen) and BBJ check of candidate ADRs | Figure S14, Table S24 |
| 27 | `Make_manuscript_figures.R` | Final main figures (2–6 and triangulation figure) | Figures 2–7 |
| 28 | `Make_supplementary_tables.R` | Supplementary Tables S1–S24 in one workbook | Tables S1–S24 |
| 29 | `Make_supplementary_figures.R` | Supplementary Figures S1–S15 in one Word document | Figures S1–S15 |

`MR_helpers.R` holds functions shared by the R1–R13 scripts.

## Notes

- UK Biobank GWAS from the linear mixed-model pipeline are converted to the log-odds scale with β_logit = β_linear / [K(1 − K)], where K is the case fraction of each GWAS. Results are odds ratios per unit increase in the log-odds of genetic liability to drug use.
- The FAERS queries return counts at the time of the query, so later runs can differ slightly from the published numbers.

## License

MIT (see `LICENSE`).
