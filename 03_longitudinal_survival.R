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
  "longitudinal_setup",
  "outcome_definitions",
  "ethnicity_coding",
  "corrected_endpoint_rebuild_and_incremental_models",
  "primary_adjusted_hrs_and_unadjusted_mortality_stratum_hrs",
  "mdas_by_metabolic_phenotype",
  "mdas_by_age_group",
  "recorded_baseline_morbidity_burden",
  "mdas_density_across_phenotypes",
  "supplementary_association_re_estimation",
  "corrected_supplementary_figures",
  "original_primary_hr_forest_and_heatmap_rendering",
  "original_hr_significance_heatmap",
  "global_mdas_risk_stratum_proportions",
  "reclassification_helpers",
  "corrected_nri_and_idi",
  "cross_sectional_age_relationships",
  "chronological_age_on_each_int_score",
  "six_factor_input_preparation",
  "six_factor_cox_prediction_and_paired_bootstrap",
  "six_factor_performance_figures",
  "youngest_adult_subgroup_source",
  "young_adult_cox_models",
  "young_adult_forest",
  "baseline_morbidity_free_distributions",
  "conventional_prediction",
  "mortality_performance_plot",
  "corrected_incremental_and_calibration_rendering"
)
run_module_stage <- function(stage, envir = parent.frame()) {
  if (!stage %in% available_stages) stop("Unknown stage for this module: ", stage)
  run_analysis(stage, envir)
}
