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
  "lead_variant_effects",
  "weighted_genetic_burden_correlations",
  "individual_variant_associations",
  "variant_allele_frequencies",
  "mr_and_regional_colocalization_source",
  "enrichment_configuration",
  "enrichment_helpers",
  "go_kegg_enrichment",
  "cross_omics_correlation_network",
  "go_kegg_figures",
  "additional_figure_functions"
)
run_module_stage <- function(stage, envir = parent.frame()) {
  if (!stage %in% available_stages) stop("Unknown stage for this module: ", stage)
  run_analysis(stage, envir)
}
