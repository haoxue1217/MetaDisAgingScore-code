# Explicit coarse adjustment strategy; preserves raw ethnicity.
# Source after 00_config_helpers.R and before 01_longitudinal_incremental.R.
if (!exists("cfg")) stop("Source 00_config_helpers.R first")
recode_ethnicity_adjustment <- function(x) {
  code <- trimws(as.character(x))
  white <- c("1","1001","1002","1003")
  other <- c("2","2001","2002","2003","2004","3","3001","3002","3003","3004",
             "4","4001","4002","4003","5","6")
  missing <- is.na(code) | tolower(code) %in% c("","na","nan","unknown","-1","-3")
  unexpected <- !missing & !code %in% c(white,other)
  if (any(unexpected)) stop("Unrecognised ethnicity codes: ",
                            paste(unique(code[unexpected]),collapse=", "))
  answer <- rep(NA_character_,length(code))
  answer[!missing & code %in% white] <- "White"
  answer[!missing & code %in% other] <- "Other_reported_backgrounds"
  factor(answer,levels=c("White","Other_reported_backgrounds"))
}
cfg$ethnicity_term <- "ethnicity_adjust"
cfg$ethnicity_adjustment_note <- paste(
 "Self-reported ethnic background adjusted as White versus other reported backgrounds.",
 "Unknown/refused responses treated as missing; excluded under the shared complete-case rule.",
 "Raw ethnicity is retained. This is coarse confounding adjustment, not ethnic-specific inference.",
 "The grouping may leave residual confounding; do not describe it as six-category adjustment.",
 "Dictionary: https://biobank.ndph.ox.ac.uk/ukb/coding.cgi?id=1001")

# Preview in the configured cohort without modifying it.
preview <- get_df(cfg$survival_data_object)
need_cols(preview,"ethnicity")
preview_group <- recode_ethnicity_adjustment(preview$ethnicity)
cat("Adjustment groups (unknowns remain missing):\n")
print(table(preview_group,useNA="always"))
mapping <- unique(data.frame(Original=as.character(preview$ethnicity),
                             Adjustment=as.character(preview_group)))
mapping <- mapping[order(mapping$Original),]
print(mapping,row.names=FALSE)
write_table(mapping,file.path(output_root,"ethnicity_adjustment_mapping.csv"))
writeLines(cfg$ethnicity_adjustment_note,file.path(output_root,"ethnicity_adjustment_note.txt"))
