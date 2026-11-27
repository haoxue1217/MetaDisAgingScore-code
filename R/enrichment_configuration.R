# Edit this file, then run the two analysis scripts. Existing models are not refitted.
cfg <- list(
  project = file.path(PROJECT_ROOT, "enrichment"),
  feature_file = "model_features.csv",
  importance_file = "model_importance.csv",
  metabolite_annotation = "metabolite_annotation.csv",
  # Optional observed, non-imputed omics data in the current R session, with eid.
  observed_object = "omics_observed_data",
  # Existing imputed matrix is an explicitly labelled exploratory fallback.
  imputed_file = file.path(PROJECT_ROOT, "score_definitions/imputed_features.rds"),
  cohort_file = file.path(PROJECT_ROOT, "cox_models/analytic_cohort.rds"),
  protein_top = c(50L, 100L),
  metabolite_top = c(10L, 15L),
  primary_protein_top = 50L,
  primary_metabolite_top = 15L,
  network_protein_top = 30L,
  network_metabolite_top = 15L,
  min_pair_n = 100L,
  rho_cutoff = 0.30,
  fdr_cutoff = 0.05,
  min_genes_in_term = 3L,
  min_compounds_in_term = 2L,
  min_mapped_compounds = 5L,
  # KEGG/Reactome may require internet/package installation; GO uses local OrgDb.
  use_reactome = TRUE,
  use_protein_kegg = FALSE,
  use_metabolite_kegg = TRUE,
  within_phenotype = TRUE,
  font_family = "Times New Roman"
)
dir.create(cfg$project, recursive = TRUE, showWarnings = FALSE)
result_dir <- file.path(cfg$project, "results")
cache_dir <- file.path(cfg$project, "cache")
dir.create(result_dir, showWarnings = FALSE)
dir.create(cache_dir, showWarnings = FALSE)
