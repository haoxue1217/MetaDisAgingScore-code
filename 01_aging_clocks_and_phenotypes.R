if (!exists("run_analysis", mode = "function")) {
  module_file <- tryCatch(sys.frame(1L)$ofile, error = function(error) NULL)
  if (is.null(module_file)) {
    flag <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(flag)) module_file <- sub("^--file=", "", flag[1L])
  }
  module_dir <- Sys.getenv("MDAS_CODE_DIR", unset = if (is.null(module_file)) "." else dirname(module_file))
  shared_file <- file.path(module_dir, "00_utils_and_themes.R")
  if (!file.exists(shared_file)) stop("Set MDAS_CODE_DIR to the directory containing 00_utils_and_themes.R.")
  source(shared_file, local = TRUE)
  rm(module_file, module_dir, shared_file)
}

available_stages <- c(
  "metabolic_phenotype_definitions",
  "clock_inputs_and_pac_construction",
  "metaboagemort_construction",
  "phenoage_construction",
  "phenoage_panels",
  "pac_panels",
  "metaboagemort_panels",
  "inflammatory_markers_and_adjusted_associations",
  "psychological_distress",
  "leukocyte_telomere_length",
  "frailty_distribution_status_and_regression",
  "bioage_panels",
  "gold_bioage_panels",
  "lehallier_like_clock_panels",
  "differential_protein_analysis",
  "nwmo_differential_proteins_and_pathway_analyses",
  "mho_and_muo_differential_proteins_and_enrichment",
  "core_protein_heatmap",
  "metabolic_aging_score_calculation_and_plots",
  "metabolic_aging_score_redraw",
  "metabolic_health_score_calculation_and_plots",
  "pls_da_aggregates",
  "pls_da_figures"
)
run_module_stage <- function(stage, envir = parent.frame()) {
  if (!stage %in% available_stages) stop("Unknown stage for this module: ", stage)
  run_analysis(stage, envir)
}
