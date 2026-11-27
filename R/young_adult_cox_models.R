Sys.setlocale("LC_ALL", "English_United States.utf8")
library(survival)

input <- analysis_folder("cox_models")
cohort <- readRDS(file.path(input, "analytic_cohort.rds"))
cohort <- cohort[, nzchar(names(cohort)), drop = FALSE]
endpoints <- read.csv(file.path(input, "config/outcome_definitions.csv"))
stopifnot(nrow(cohort) == 24919, !anyDuplicated(cohort$eid),
          sum(cohort$status_death) == 2739, nrow(endpoints) == 10)
young <- cohort[!is.na(cohort$Age) & cohort$Age < 45, , drop = FALSE]
ethnicity <- trimws(as.character(young$ethnicity))
missing_ethnicity <- is.na(ethnicity) | tolower(ethnicity) %in% c("unknown", "-1", "-3", "", "na")
young$ethnicity_adjust <- factor(
  ifelse(missing_ethnicity, NA,
         ifelse(ethnicity %in% c("1", "1001", "1002", "1003"), "White", "Other_reported_backgrounds"))
)
for (variable in c("Sex", "education", "Smoke", "Alcohol")) {
  young[[variable]] <- factor(young[[variable]])
}

form <- Surv(follow_up, event) ~ MDAS_v2_INT + Age + Sex + ethnicity_adjust + Smoke + education + strata(Alcohol)
results <- lapply(seq_len(nrow(endpoints)), function(index) {
  endpoint <- endpoints[index, ]
  eligible <- if (is.na(endpoint$prevalent)) young else
    young[which(young[[endpoint$prevalent]] == 0), , drop = FALSE]
  eligible$follow_up <- eligible[[endpoint$time]]
  eligible$event <- eligible[[endpoint$event]]
  analysis <- eligible[which(complete.cases(eligible[, all.vars(form), drop = FALSE]) &
                              eligible$follow_up > 0), , drop = FALSE]
  analysis <- droplevels(analysis)
  stopifnot(max(analysis$Age) < 45)
  accounting <- data.frame(
    Outcome = endpoint$Outcome, N_under_45 = nrow(young), N_at_risk = nrow(eligible),
    N_model = nrow(analysis), Events = sum(analysis$event),
    Min_age = min(analysis$Age), Max_age = max(analysis$Age)
  )
  if (accounting$Events < 5) {
    return(cbind(accounting, HR = NA_real_, Lower = NA_real_, Upper = NA_real_, P = NA_real_,
                 PH_MDAS_P = NA_real_, PH_Global_P = NA_real_, Finite_fit = NA, Warnings = "Fewer than 5 events"))
  }
  warnings <- character()
  fit <- withCallingHandlers(
    coxph(form, data = analysis, x = TRUE, y = TRUE, singular.ok = FALSE),
    warning = function(warning) {
      warnings <<- c(warnings, conditionMessage(warning))
      invokeRestart("muffleWarning")
    }
  )
  stopifnot(fit$n == nrow(analysis), fit$nevent == sum(analysis$event),
            max(analysis$Age) < 45)
  model <- summary(fit)
  term <- "MDAS_v2_INT"
  ph <- tryCatch(cox.zph(fit)$table, error = function(error) NULL)
  finite_fit <- !length(warnings) && all(is.finite(model$coefficients)) &&
    all(model$coefficients[, "se(coef)"] < 10)
  cbind(
    accounting,
    HR = model$conf.int[term, "exp(coef)"], Lower = model$conf.int[term, "lower .95"],
    Upper = model$conf.int[term, "upper .95"], P = model$coefficients[term, "Pr(>|z|)"],
    PH_MDAS_P = ph[term, "p"], PH_Global_P = ph["GLOBAL", "p"],
    Finite_fit = finite_fit, Warnings = paste(warnings, collapse = " | ")
  )
})
results <- do.call(rbind, results)
write.csv(results, file.path(OUTPUT_ROOT, "young_adult_models.csv"), row.names = FALSE)
print(results, row.names = FALSE)
