# Simulation Scripts for Single- and Multi-Ancestry GWAS

This repository contains the analysis scripts used to evaluate mapping precision in single-ancestry and multi-ancestry genome-wide association studies (GWAS). The workflow is based on simulation analyses using whole-genome sequencing data and includes genotype preparation, principal component analysis, phenotype simulation, GWAS, mapping precision evaluation, ancestry-composition analyses, statistical power analyses, false-positive rate analyses, and Bayesian fine-mapping.

The repository is organised into two main directories:

```text
main/   Main GWAS mapping precision and fine-mapping analyses
FPR/    False-positive rate and matched variant-size analyses
```

## Repository structure

### `main/`

The `main/` directory contains the scripts used for the primary GWAS mapping precision, ancestry-composition, power, and fine-mapping analyses.

| File | Description |
|---|---|
| `all_ana.sh` | Integrated simulation pipeline for the primary single-ancestry and multi-ancestry analyses. Runs common- and rare-variant simulations, pooled and ancestry-specific GWAS, SuSiE and SuSiEx fine-mapping, and LD-based mapping precision evaluation. |
| `common_pooled_hsq.sh` | Runs quantitative-trait simulations across different genetic effect sizes for common variants in the pooled EUR5K + AFR5K sample, followed by GWAS adjusted for PC1–PC10. |
| `rare_all_hsq.sh` | Runs rare-variant simulations across different genetic effect sizes and compares EUR-only, pooled EUR–AFR, and ancestry-specific/meta-analysis settings. |
| `eur_hsq_pc.sh` | Evaluates GWAS and fine-mapping power across different genetic effect sizes using SuSiE for European-only analyses and SuSiEx for multi-ancestry analyses. |
| `pca.sh` | Generates PC1–PC10 covariates for the main European- and African-ancestry genotype datasets after LD pruning. |
| `pooled_pca.sh` | Generates PC1–PC10 covariates for pooled EUR–AFR datasets with different numbers of African-ancestry participants. |
| `dif_afr_pooled_prepare.sh` | Constructs matched total-sample-size EUR–AFR genotype datasets with different ancestry compositions. |
| `pooled_difafr_pc.sh` | Generates PC1–PC10 covariates for the matched 10,000-participant EUR–AFR datasets used in ancestry-composition analyses. |
| `pooled_diff_afr.sh` | Runs pooled GWAS simulations for different EUR–AFR ancestry compositions while keeping the total sample size fixed. |
| `pooled_hsq_merge.sh` | Merges task-level common-variant pooled simulation results across array jobs. |
| `major_merge.sh` | Merges the final task-level outputs from pooled GWAS, European-only GWAS, SuSiE, and SuSiEx analyses. |

### `FPR/`

The `FPR/` directory contains scripts used to evaluate genome-wide false-positive rates under the null hypothesis and to determine whether differences in the number or composition of tested variants influence false-positive rates.

| File | Description |
|---|---|
| `FPR_pooled_prepare.sh` | Prepares pooled EUR5K + AFR5K common- and rare-variant genotype datasets by chromosome-wise merging of European- and African-ancestry data. |
| `false_variants_pc.sh` | Generates PC1–PC10 covariates for the EUR10K all-variant, common-variant, and rare-variant datasets used in standard false-positive rate analyses. |
| `fpr.sh` | Runs additional null simulations for standard false-positive rate analyses in pooled EUR5K + AFR5K and EUR10K samples for all, common, and rare variants. |
| `extract.sh` | Constructs matched variant sets across EUR5K, AFR5K, and EUR10K and generates pooled and EUR10K genotype datasets containing identical variants for matched variant-size analyses. |
| `pca.sh` | Generates common-variant PC1–PC10 covariates for the pooled EUR5K + AFR5K and EUR10K matched-variant datasets. |
| `match_var.sh` | Runs matched variant-size false-positive rate simulations using identical variant sets in pooled EUR5K + AFR5K and EUR10K analyses. |
| `match_fpr.sh` | Runs additional matched variant-size null simulations with PC1–PC10 adjustment for all, common, and rare variant sets. |
| `merge_fpr_results.sh` | Merges task-level outputs from the additional standard false-positive rate simulations and performs basic completeness checks. |

## Analysis overview

The main analyses compare European-only and multi-ancestry GWAS while controlling the total sample size. Simulated causal variants are used to quantify the ability of each design to localise the underlying causal signal.

Mapping precision is evaluated using several complementary measures, including:

- physical distance between the lead and causal variants
- differences in minor allele frequency
- linkage disequilibrium between the lead and causal variants
- exact identification of the causal variant as the lead variant

Additional simulations evaluate how mapping precision changes with the proportion of African-ancestry participants.

Bayesian fine-mapping analyses compare:

- **SuSiE** for single-ancestry European analyses
- **SuSiEx** for multi-ancestry analyses

Fine-mapping performance is evaluated using posterior inclusion probabilities, causal-variant identification, credible-set coverage, and credible-set size.

## False-positive rate analyses

False-positive rates are assessed using simulated phenotypes generated under the null hypothesis.

Two complementary analyses are included:

1. **Standard false-positive rate analysis**

   European-only and pooled multi-ancestry GWAS are evaluated using their original variant sets.

2. **Matched variant-size analysis**

   Variants are matched across EUR5K, AFR5K, and EUR10K datasets so that European-only and multi-ancestry analyses test identical variant sets. This analysis evaluates whether differences in the number or composition of tested variants contribute to differences in genome-wide false-positive rates.

Both analyses are performed separately for all variants, common variants, and rare variants.

## Main software

The analyses were primarily performed using:

- **PLINK / PLINK 2**
- **GCTA**
- **R**
- **SuSiE**
- **SuSiEx**

Bash scripts and SLURM were used to automate analyses and submit jobs in a high-performance computing environment.

## Notes

The scripts were developed for a Linux high-performance computing environment using SLURM.

Software paths, input directories, output directories, memory allocations, thread numbers, and other cluster-specific settings are hard-coded in several scripts and should be modified before reuse on another computing system.

The scripts are intended to reproduce the simulation, GWAS mapping precision, false-positive rate, and fine-mapping analyses used in this study rather than serve as standalone general-purpose software.
