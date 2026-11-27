# MDAS Analysis Code

This repository provides the R analysis and plotting scripts for the MetaDisAging Score (MDAS) study. The five numbered module scripts register named analysis stages implemented under `R/`, and `figure_script_index.csv` maps figure panels to their corresponding scripts.

## Setup and Usage

Configure the environment variables before running the scripts:

- `MDAS_CODE_DIR`: Repository root directory (defaults to the current working directory or module directory).
- `MDAS_DATA_DIR`: Directory containing authorized cohort data files.
- `MDAS_ANALYSIS_DIR`: Directory containing prepared analysis input objects.
- `MDAS_OUT_DIR`: Writable output directory for generated tables and figures (defaults to `results/` under the repository root).

In a fresh R session started at the repository root, load the shared setup and required packages, source a module script, and run a stage:

```r
source("00_utils_and_themes.R")
load_required_packages("MR_coloc")
source("04_gwas_and_postgwas.R")
run_module_stage("mr_and_regional_colocalization_source")
```

Each numbered module can also locate and load `00_utils_and_themes.R` automatically when sourced by file path. Use a fresh R session per workflow, and run stages in order when a stage depends on objects created earlier. Standalone command-line scripts retain their positional arguments and should be executed directly from plain-text `.R` files.

## Workflows and Inputs

| Workflow | Required access | Principal inputs |
| --- | --- | --- |
| UK Biobank cohort preparation, aging clocks, MDAS scoring, PLS-DA, and survival modeling | Approved UK Biobank data access | Baseline phenotypes, proteomic and metabolomic profiles, hospital inpatient records, and prepared cohort/model objects |
| BCAMS genotype, phenotype, and biomarker analyses | Approved BCAMS data access | Authorized BCAMS datasets and summary statistics |
| Mendelian randomization and colocalization plotting | Permitted summary inputs | Place permitted summary tables under `source_data/MR` and `source_data/coloc` (no OpenGWAS token required in plotting mode) |
| Live Mendelian randomization and regional queries via OpenGWAS | Authorized OpenGWAS access | `OPENGWAS_JWT` environment variable and estimation flags enabled |
| PLS-DA and GO/KEGG enrichment figure rendering | Precomputed summary outputs | PLS-DA summaries and pathway enrichment tables |

## Input File Layout

Place authorized input files under `MDAS_DATA_DIR` using the relative paths below (or specify explicit paths via environment variables where supported):

| Input file | Expected relative path under `MDAS_DATA_DIR` |
| --- | --- |
| `ICD10_date_inpatient_record_250307.csv` | `clinical_endpoints/ICD10_date_inpatient_record_250307.csv` |
| `data_for_Machine.csv` | `multi_omics/data_for_Machine.csv` |
| `imputed_data.csv` | `multi_omics/imputed_data.csv` |
| `cox_analysis_MDAS_v2.csv` | `mdas/cox_analysis_MDAS_v2.csv` |
| `Full Data Table-four.xlsx` | `bcams/genotype_phenotype_groups.xlsx` |
| `Full Data Table.xlsx` | `bcams/genotype_phenotype_data.xlsx` |
| `aging_data_complete.csv` | `metabolomic_clocks/metabolic_aging_score/aging_data_complete.csv` |
| `metabohealth_complete.csv` | `metabolomic_clocks/metabohealth/metabohealth_complete.csv` |

Optional environment variables include `MDAS_BASELINE_FILE`, `MDAS_PROTEOMIC_FILE`, `MDAS_PAC_OUTPUT`, `MDAS_METABOAGE_OUTPUT`, `MDAS_METABOLIC_AGING_INPUT`, and `MDAS_METABOHEALTH_INPUT`.

## Methodological Notes and Data Boundaries

- **Controlled-access cohort data:** Individual-level UK Biobank and BCAMS records, fitted workspace objects, and API credentials are not included in this repository and require appropriate data access approvals.
- **Survival and risk models:** Cox models evaluate longitudinal outcomes up to the administrative censoring date of 30 November 2022, with outcome-specific baseline exclusions where applicable; net-risk analyses treat competing deaths as censoring.
- **Score weights and evaluation:** XGBoost models were trained on class-balanced training data, weight signs for the continuous scores were derived from SHAP values, and downstream longitudinal cross-validation evaluated outcome prediction given those scores.
- **External platform panels:** Panels generated from external tools or browser platforms (such as FUMA or LocusZoom) require their corresponding platform exports rather than standalone R scripts.


### Files distributed with the code

This code-only repository contains R scripts, documentation, and the figure-to-script index.
The MR and colocalization plotting stages require separately supplied permitted summary
inputs under source_data/MR and source_data/coloc. Participant records and fitted
workspaces are available only through the relevant controlled access pathways.
