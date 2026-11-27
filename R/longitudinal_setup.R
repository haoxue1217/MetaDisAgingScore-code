# Source this first in the restored, corrected R session.

analysis_dir <- file.path(PROJECT_ROOT, "analysis_support")
output_root <- file.path(OUTPUT_ROOT, "longitudinal")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
cfg <- list(seed = 20261108L, folds = 5L, bootstrap = 500L, horizon = 10,
            endpoint_definition_verified = FALSE, time_unit_is_years = FALSE,
            score_version_verified = FALSE,
            survival_data_object = "cox_icd",
            risk_data_object = "traditional_risk_data",
            # Names on the right are columns in traditional_risk_data.
            risk_map = c(BMI = "BMI", SBP = "SBP", DBP = "DBP",
                         HDL = "HDL", TG = "TG", Glucose = "glucose"),
            # Add baseline treatment covariates only after checking their coding.
            additional_risk_terms = character(),
            # Existing scores use test-set SHAP directions: retain this disclosure.
            score_validation_note = "Held-out SHAP contributions determined score-weight signs. Longitudinal cross-validation used the resulting scores.")

# For disease outcomes, specify a verified 0/1 baseline prevalent-case column.
# The suggested baseline_* names are INPUT CONTRACTS, not observed existing fields.
outcomes <- data.frame(
  Outcome = c("Mortality", "Heart_failure", "MI", "Hypertension", "T2D",
              "Stroke", "COPD", "Dementia", "Cancer", "CKD"),
  time = c("time_cox", "time_Heart_failure", "time_Myocardial_Infarction",
           "time_Hypertension", "time_T2D", "time_Stroke", "time_COPD",
           "time_Dementia", "time_Cancer", "time_CKD"),
  event = c("status_death", "status_Heart_failure", "status_Myocardial_Infarction",
            "status_Hypertension", "status_T2D", "status_Stroke", "status_COPD",
            "status_Dementia", "status_Cancer", "status_CKD"),
  prevalent = c(NA, "baseline_HF", "baseline_MI", "baseline_HTN", "baseline_T2D",
                "baseline_Stroke", "baseline_COPD", "baseline_Dementia",
                "baseline_Cancer", "baseline_CKD"), stringsAsFactors = FALSE)

need_cols <- function(d, cols) {
  missing <- setdiff(cols, names(d))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "))
}
get_df <- function(name) {
  if (!exists(name, envir = .GlobalEnv)) stop("Missing R object: ", name)
  as.data.frame(get(name, envir = .GlobalEnv))
}
write_table <- function(x, file) write.csv(x, file, row.names = FALSE, na = "NA")
ci95 <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 20) return(c(NA_real_, NA_real_))
  unname(quantile(x, c(.025, .975)))
}
make_folds <- function(y, k, seed) {
  set.seed(seed)
  f <- integer(length(y))
  for (v in unique(y)) {
    ids <- which(y == v)
    if (length(ids) < k) stop("Too few observations/events for stratified folds")
    f[ids] <- sample(rep(seq_len(k), length.out = length(ids)))
  }
  f
}
open_pdf <- function(file, width = 6, height = 5) {
  if (!capabilities("cairo")) stop("Cairo PDF unavailable")
  font_dir <- file.path(Sys.getenv("WINDIR", Sys.getenv("MDAS_WINDOWS_DIR")), "Fonts")
  if (!all(file.exists(file.path(font_dir, c("times.ttf", "timesbd.ttf"))))) {
    stop("Times New Roman regular/bold not found")
  }
  if ("showtext" %in% loadedNamespaces()) showtext::showtext_auto(FALSE)
  cairo_pdf(file, width = width, height = height, family = "Times New Roman")
  par(family = "Times New Roman", font.axis = 2, font.lab = 2,
      lwd = 1.8, las = 1, bty = "l", mar = c(4.5, 4.7, 3, 1))
}
# Separate draw call per tick label; preserve live, editable text.
bold_axis <- function(side, at, labels = format(at, trim = TRUE)) {
  axis(side, at = at, labels = FALSE, lwd = 1.8, lwd.ticks = 1.6)
  for (i in seq_along(at)) mtext(labels[i], side = side, at = at[i],
                                line = .65, font = 2, las = 1, cex = .85)
}
writeLines(capture.output(sessionInfo()), file.path(output_root, "sessionInfo.txt"))
saveRDS(cfg, file.path(output_root, "initial_config.rds"))
