baseline_file <- Sys.getenv("MDAS_BASELINE_FILE")
if (!nzchar(baseline_file)) stop("Set MDAS_BASELINE_FILE to the baseline UK Biobank CSV.")
data <- data.table::fread(baseline_file)

required_fields <- c(
  "eid", "p31", "p21001_i0", "p4080_i0_a0", "p4080_i0_a1",
  "p4079_i0_a0", "p4079_i0_a1", "p30750_i0",
  "p30870_i0", "p30760_i0"
)
glucose_field <- if ("fasting_glucose" %in% names(data)) "fasting_glucose" else "p30740_i0"
required_fields <- c(required_fields, glucose_field)
missing_fields <- setdiff(required_fields, names(data))
if (length(missing_fields)) {
  stop("Missing baseline fields: ", paste(missing_fields, collapse = ", "))
}

# UK Biobank fields 6153 (women) and 6177 (men) are multiple-response fields.
# Read every available baseline array or a field containing delimited codes.
medication_flags <- function(data, field, sex, valid_codes) {
  flags <- matrix(NA, nrow = nrow(data), ncol = 3L)
  eligible <- which(data$p31 == sex)
  if (!length(eligible)) return(flags)

  columns <- grep(paste0("^p", field, "_i0(_a[0-9]+)?$"), names(data), value = TRUE)
  if (!length(columns)) stop("Missing baseline medication field p", field, "_i0.")

  observed <- rep(FALSE, length(eligible))
  selected <- matrix(FALSE, nrow = length(eligible), ncol = 3L)
  valid_pattern <- paste(c(valid_codes, -1L, -3L), collapse = "|")
  for (column in columns) {
    value <- trimws(as.character(data[[column]][eligible]))
    value <- gsub("[\\[\\](){}]", "", value, perl = TRUE)
    value <- gsub("[ ,;|]+", ",", trimws(value))
    present <- !is.na(value) & nzchar(value)
    if (any(!grepl(paste0("^(", valid_pattern, ")(,(", valid_pattern, "))*$"),
                   value[present]))) {
      stop("Unexpected medication coding in ", column, ". Supply numeric UK Biobank response codes.")
    }
    observed_pattern <- paste(valid_codes, collapse = "|")
    observed <- observed | grepl(paste0("(^|,)(", observed_pattern, ")(,|$)"), value)
    for (code in 1:3) {
      selected[, code] <- selected[, code] | grepl(paste0("(^|,)", code, "(,|$)"), value)
    }
  }
  flags[eligible[observed], ] <- selected[observed, , drop = FALSE]
  flags
}

female_medication <- medication_flags(data, 6153, 0, c(-7L, 1:5))
male_medication <- medication_flags(data, 6177, 1, c(-7L, 1:3))
medication <- female_medication
medication[which(data$p31 == 1), ] <- male_medication[which(data$p31 == 1), , drop = FALSE]

data$lipid_lowering_medication <- medication[, 1L]
data$antihypertensive_medication <- medication[, 2L]
data$insulin_medication <- medication[, 3L]
data$glucose_lowering_medication <- data$insulin_medication

# Optional validated baseline flag covering any antidiabetic medication,
# including non-insulin treatment identified from medication records.
if ("antidiabetic_medication" %in% names(data)) {
  antidiabetic <- data$antidiabetic_medication
  if (any(!is.na(antidiabetic) & !antidiabetic %in% c(0, 1))) {
    stop("antidiabetic_medication must contain 0, 1, or NA.")
  }
  known <- !is.na(antidiabetic)
  data$glucose_lowering_medication[known] <-
    antidiabetic[known] == 1 | data$insulin_medication[known] %in% TRUE
}

data$BMI <- data$p21001_i0
data$sys_bp <- (data$p4080_i0_a0 + data$p4080_i0_a1) / 2
data$dia_bp <- (data$p4079_i0_a0 + data$p4079_i0_a1) / 2

# A treatment report qualifies even when its corresponding measurement is missing.
with_treatment <- function(measured, treated) {
  as.integer(measured | (treated %in% TRUE))
}

sbp_high <- ifelse(data$sys_bp > 0, data$sys_bp >= 130, NA)
dbp_high <- ifelse(data$dia_bp > 0, data$dia_bp >= 85, NA)
data$hypertension <- with_treatment(sbp_high | dbp_high, data$antihypertensive_medication)

# UK Biobank field 30750 is in mmol/mol. The threshold of 42 corresponds to 6.0%.
data$diabetes <- with_treatment(
  data[[glucose_field]] >= 5.6 | data$p30750_i0 >= 42,
  data$glucose_lowering_medication
)
data$TG <- with_treatment(data$p30870_i0 >= 1.7, data$lipid_lowering_medication)
hdl_threshold <- ifelse(data$p31 == 1, 1.03, ifelse(data$p31 == 0, 1.29, NA_real_))
data$HDL <- with_treatment(data$p30760_i0 < hdl_threshold, data$lipid_lowering_medication)

# Classify by the number of positive recorded components, as in the cohort workflow.
components <- cbind(data$hypertension, data$diabetes, data$TG, data$HDL)
data$meta_health <- as.integer(rowSums(components, na.rm = TRUE) >= 2L)
data$meta_health[rowSums(!is.na(components)) == 0L] <- NA_integer_

data$category <- rep(NA_character_, nrow(data))
normal_weight <- which(data$BMI >= 18.5 & data$BMI < 25)
overweight_obesity <- which(data$BMI >= 25)
data$category[normal_weight] <- ifelse(data$meta_health[normal_weight] == 1, "NWMO", "NWMH")
data$category[overweight_obesity] <- ifelse(data$meta_health[overweight_obesity] == 1, "MUO", "MHO")

print(table(data$category, useNA = "always"))
