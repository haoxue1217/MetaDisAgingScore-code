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
  "original_multi_omics_model_training",
  "gain_importance_and_shap_plotting",
  "mdas_gain_shap_weights",
  "feature_importance_and_shap_visualization",
  "signed_feature_weights_and_continuous_mdas",
  "mdas_versus_individual_clocks_roc_plotting",
  "bmi_stratified_score_distributions",
  "six_model_performance_summary",
  "original_xgboost_pairwise_roc_rendering",
  "original_classification_calibration",
  "observed_feature_recovery",
  "repeated_participant_level_classifiers",
  "repeated_auc_and_pairwise_plots",
  "participant_probability_scatterplots"
)
run_module_stage <- function(stage, envir = parent.frame()) {
  if (!stage %in% available_stages) stop("Unknown stage for this module: ", stage)
  run_analysis(stage, envir)
}
