# Run from the repository root or set MDAS_CODE_DIR.
options(stringsAsFactors = FALSE)
CODE_ROOT <- normalizePath(Sys.getenv("MDAS_CODE_DIR", unset = if (exists("module_dir", inherits = FALSE)) module_dir else "."), mustWork = TRUE)
ORIGINAL_DATA_ROOT <- Sys.getenv("MDAS_DATA_DIR", unset = file.path(CODE_ROOT, "inputs"))
PROJECT_ROOT <- Sys.getenv("MDAS_ANALYSIS_DIR", unset = file.path(CODE_ROOT, "analysis_inputs"))
OUTPUT_ROOT <- Sys.getenv("MDAS_OUT_DIR", unset = file.path(CODE_ROOT, "results"))
dir.create(OUTPUT_ROOT, recursive = TRUE, showWarnings = FALSE)

PHENOTYPE_COLOURS <- c(NWMH = "#F7F1D2", MHO = "#99A4C2", NWMO = "#DE9292", MUO = "#E69D7F")
PLS_COLOURS <- colorspace::sequential_hcl(9, h = 245, c = c(37, 14), l = c(55, 93), rev = TRUE)
manuscript_theme <- function(base_size = 10, family = "Times New Roman", style = c("classic", "boxed")) {
  style <- match.arg(style)
  theme <- switch(style, classic = ggplot2::theme_classic, boxed = ggplot2::theme_bw)
  theme(base_size = base_size, base_family = family)
}
analysis_folder <- function(module) {
  generated <- file.path(OUTPUT_ROOT, module)
  if (dir.exists(generated)) generated else file.path(PROJECT_ROOT, module)
}
analysis_output <- function(...) {
  path <- file.path(OUTPUT_ROOT, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}
run_analysis <- function(stage, envir = parent.frame()) {
  stopifnot(is.character(stage), length(stage) == 1L, grepl("^[a-z0-9_]+$", stage))
  path <- file.path(CODE_ROOT, "R", paste0(stage, ".R"))
  if (!file.exists(path)) stop("Unknown analysis stage: ", stage)
  sys.source(path, envir = envir, keep.source = FALSE)
}

# Package names are declared once; choose the required analysis environment.
PACKAGE_SETS <- list(
  manuscript = c("data.table", "dplyr", "tableone", "stats", "writexl", "stringr", "lubridate", "ggplot2", "ggpubr", "rstatix", "tidyr", "grid", "emmeans", "ROSE", "UBL", "themis", "caret", "xgboost", "corrplot", "tidyverse", "fmsb", "tibble", "viridis", "reshape2", "ComplexHeatmap", "circlize", "broom", "ggh4x", "scales", "gt", "gghalves", "survival", "ggsignif", "readxl", "forcats", "clusterProfiler", "org.Hs.eg.db", "enrichplot", "hrbrthemes", "introdataviz", "RColorBrewer", "multcompView", "pROC", "patchwork", "nricens", "survIDINRI", "readr", "purrr", "httr", "jsonlite", "splines"),
  enrichment = c("ggplot2", "patchwork", "colorspace", "AnnotationDbi", "GO.db", "org.Hs.eg.db", "clusterProfiler"),
  PLS_DA = c("data.table", "mixOmics", "ggplot2", "patchwork", "colorspace"),
  MR_coloc = c("data.table", "dplyr", "readr", "stringr", "purrr", "tidyr", "ggplot2", "httr", "jsonlite", "scales")
)
load_required_packages <- function(set = "manuscript") {
  stopifnot(set %in% names(PACKAGE_SETS))
  for (pkg in PACKAGE_SETS[[set]]) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Required package is not installed: ", pkg)
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}
