# Source after 00 and corrected scores. Creates NEW cox_icd_all; preserves cox_icd.

if (!exists("cfg")) stop("Source 00_config_helpers.R first")
if (!exists("endpoint_cfg")) endpoint_cfg <- list(
  admin_date = "2022-11-30",
  administrative_date_confirmed = FALSE,
  definitions_and_sources_confirmed = FALSE,
  # If available, name the loss-to-follow-up date column in cox_analysis.
  loss_date_column = NULL,
  no_recorded_loss_date_confirmed = FALSE,
  icd_file = file.path(ORIGINAL_DATA_ROOT, "clinical_endpoints/ICD10_date_inpatient_record_250307.csv"),
  original_score_reference = file.path(ORIGINAL_DATA_ROOT, "mdas/cox_analysis_MDAS_v2.csv"),
  clean_definition = file.path(PROJECT_ROOT, "score_definitions/mdas_clean.rds")
)
summary_dir <- file.path(output_root,"config")
dir.create(summary_dir,recursive=TRUE,showWarnings=FALSE)
date_checked <- function(x,label) {
  if(inherits(x,"Date")) return(x)
  if(inherits(x,"POSIXt")) return(as.Date(x))
  if(is.numeric(x)) stop(label,": numeric date origin unknown; convert explicitly")
  txt <- trimws(as.character(x))
  txt[txt %in% c("","NA","NaN")] <- NA_character_
  if(any(!is.na(txt) & !grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}($|[ T])",txt)))
    stop(label,": expected ISO dates YYYY-MM-DD; inspect format first")
  ans <- as.Date(substr(txt,1,10),format="%Y-%m-%d")
  if(any(!is.na(txt)&is.na(ans))) stop(label,": unparseable date")
  ans
}
base <- get_df("cox_analysis")
need_cols(base,c("eid","assessment_date","death_date","MDAS_v2_INT","MDAS_clean_INT"))
stopifnot(!anyNA(base$eid),!anyDuplicated(base$eid))

# Compare original MDAS INT to saved earlier reference, individually by eid.
ref <- as.data.frame(fread(endpoint_cfg$original_score_reference,select=c("eid","MDAS_v2_INT")))
stopifnot(!anyDuplicated(ref$eid))
ix <- match(as.character(base$eid),as.character(ref$eid))
if(anyNA(ix)) stop("Some participants absent from original score reference")
old_diff <- abs(base$MDAS_v2_INT-ref$MDAS_v2_INT[ix])
if(any(!is.finite(old_diff))) stop("Missing/nonfinite original score comparison")

# Recompute corrected clean from exported weights and frozen preprocessing.
def <- readRDS(endpoint_cfg$clean_definition)
features <- def$weights$Feature[def$weights$Direction!=0]
wt <- def$weights$Weight[def$weights$Direction!=0]
imp <- get_df("imputed_data")
need_cols(imp,c("eid",features));stopifnot(!anyDuplicated(imp$eid))
x <- as.matrix(imp[,features,drop=FALSE]);mu <- def$feature_means[features];sd <- def$feature_sds[features]
stopifnot(is.numeric(x),all(is.finite(mu)),all(is.finite(sd)))
z <- matrix(0,nrow(x),ncol(x));v <- sd>0
z[,v] <- sweep(sweep(x[,v,drop=FALSE],2,mu[v],"-"),2,sd[v],"/")
stopifnot(all(is.finite(z)))
raw <- as.numeric(z %*% wt)
expected <- qnorm((rank(raw,na.last="keep")-.5)/sum(!is.na(raw)))
ix <- match(as.character(base$eid),as.character(imp$eid))
if(anyNA(ix)) stop("Some participants absent from clean scoring population")
clean_diff <- abs(base$MDAS_clean_INT-expected[ix])
if(any(!is.finite(clean_diff))) stop("Missing/nonfinite clean score comparison")
score_check <- data.frame(Score=c("MDAS_v2_INT","MDAS_clean_INT"),
 Compared_N=nrow(base),Maximum_absolute_difference=c(max(old_diff),max(clean_diff)),
 Pass=c(max(old_diff)<1e-8,max(clean_diff)<1e-8))
print(score_check);write_table(score_check,file.path(summary_dir,"score_version_numeric_check.csv"))
if(!all(score_check$Pass)) stop("Score mismatch: resolve before endpoint analysis")
cfg$score_numeric_checks_passed <- TRUE

start <- date_checked(base$assessment_date,"assessment_date")
death <- date_checked(base$death_date,"death_date")
admin <- date_checked(endpoint_cfg$admin_date,"admin_date")
stopifnot(length(admin)==1L,!is.na(admin))
if(anyNA(start)) stop("Missing baseline assessment dates")
if(any(!is.na(death)&death<=start)) stop("Death on/before baseline: resolve date/inclusion conflict")
loss <- rep(as.Date(NA),nrow(base))
if(!is.null(endpoint_cfg$loss_date_column)) {
  need_cols(base,endpoint_cfg$loss_date_column)
  loss <- date_checked(base[[endpoint_cfg$loss_date_column]],"loss date")
}
if(any(!is.na(loss)&loss<=start)) stop("Loss to follow-up on/before baseline")
end_nonfatal <- pmin(rep(admin,nrow(base)),death,loss,na.rm=TRUE)
end_mortality <- pmin(rep(admin,nrow(base)),loss,na.rm=TRUE)
if(any(end_nonfatal<=start) || any(end_mortality<=start)) stop("Nonpositive follow-up")
cox_icd_all <- base
cox_icd_all$status_death <- as.integer(!is.na(death)&death<=end_mortality)
death_end <- end_mortality
death_end[cox_icd_all$status_death==1L] <- death[cox_icd_all$status_death==1L]
cox_icd_all$time_cox <- as.numeric(death_end-start)/365.25

# Preserves the old analytic definitions for comparability, exposes their boundaries.
# Outcome definitions use the available inpatient diagnoses.
definitions <- data.frame(
 Outcome=c("Heart_failure","MI","Hypertension","T2D","Stroke","COPD","Dementia","Cancer","CKD"),
 Pattern=c("^(I50|I110|I130|I132)","^(I21|I22|I252)","^I10","^E11",
           "^(I6[0-4]|G45)","^J4[1-4]","^(F0[0-3]|G30)","^C[0-9]","^N1[8-9]"),
 time=c("time_Heart_failure","time_Myocardial_Infarction","time_Hypertension","time_T2D",
        "time_Stroke","time_COPD","time_Dementia","time_Cancer","time_CKD"),
 event=c("status_Heart_failure","status_Myocardial_Infarction","status_Hypertension","status_T2D",
         "status_Stroke","status_COPD","status_Dementia","status_Cancer","status_CKD"),
 prevalent=c("baseline_HF","baseline_MI","baseline_HTN","baseline_T2D","baseline_Stroke",
             "baseline_COPD","baseline_Dementia","baseline_Cancer","baseline_CKD"),
 Note=c("Includes hypertensive heart disease codes","Includes old MI I25.2","Essential hypertension only",
        "Type 2 diabetes only","Includes TIA G45; label/definition requires review", "J41-J44 only",
        "Includes F00-F03 and G30","Malignant neoplasms C codes", "Includes N19 unspecified kidney failure"))
rec <- fread(endpoint_cfg$icd_file,select=c("ID","ICD10_record","diagnosis_time"))
rec <- rec[as.character(ID) %in% as.character(base$eid)]
rec[, code := gsub("[. ]","",toupper(trimws(as.character(ICD10_record))))]
rec[, dx := date_checked(diagnosis_time,"ICD diagnosis_time")]
missing_dates <- sum(is.na(rec$dx))
flow <- list()
for(j in seq_len(nrow(definitions))) {
  dd <- definitions[j,]
  # Earliest date within this supplied inpatient source; not earliest across all sources.
  first <- rec[grepl(dd$Pattern,code)&!is.na(dx),.(first=min(dx)),by=ID]
  first_date <- first$first[match(as.character(base$eid),as.character(first$ID))]
  baseline <- as.integer(!is.na(first_date)&first_date<=start)
  incident <- as.integer(!is.na(first_date)&first_date>start&first_date<=end_nonfatal&baseline==0L)
  finish <- end_nonfatal;finish[incident==1L] <- first_date[incident==1L]
  follow <- as.numeric(finish-start)/365.25
  stopifnot(all(follow>0),all(finish<=end_nonfatal))
  cox_icd_all[[dd$prevalent]] <- baseline
  cox_icd_all[[dd$event]] <- incident
  cox_icd_all[[dd$time]] <- follow
  cox_icd_all[[paste0("first_date_",dd$Outcome)]] <- first_date
  ok <- baseline==0L
  flow[[dd$Outcome]] <- data.frame(Outcome=dd$Outcome,N_total=nrow(base),
    Baseline_prevalent=sum(baseline),N_at_risk=sum(ok),Events=sum(incident[ok]),
    Person_years=sum(follow[ok]),Median_followup_years=median(follow[ok]),
    Diagnoses_after_censor=sum(!is.na(first_date)&first_date>end_nonfatal))
}
flow$Mortality <- data.frame(Outcome="Mortality",N_total=nrow(base),Baseline_prevalent=0,
 N_at_risk=nrow(base),Events=sum(cox_icd_all$status_death),Person_years=sum(cox_icd_all$time_cox),
 Median_followup_years=median(cox_icd_all$time_cox),Diagnoses_after_censor=sum(!is.na(death)&death>end_mortality))
outcomes <- rbind(data.frame(Outcome="Mortality",time="time_cox",event="status_death",prevalent=NA_character_),
                  definitions[,c("Outcome","time","event","prevalent")])
write_table(definitions,file.path(summary_dir,"ICD_definitions_review.csv"))
write_table(do.call(rbind,flow),file.path(summary_dir,"all_outcome_at_risk_followup.csv"))
write_table(outcomes,file.path(summary_dir,"outcome_definitions.csv"))
date_comparison <- data.frame(
 Metric=c("Original_time_cox_median","Rebuilt_time_cox_median","Deaths_original","Deaths_rebuilt",
          "Time_cox_rows_differ","Death_status_rows_differ","ICD_records_missing_dates"),
 Value=c(median(base$time_cox,na.rm=TRUE),median(cox_icd_all$time_cox),
         sum(base$status_death,na.rm=TRUE),sum(cox_icd_all$status_death),
         sum(abs(base$time_cox-cox_icd_all$time_cox)>1e-6,na.rm=TRUE),
         sum(base$status_death!=cox_icd_all$status_death,na.rm=TRUE),missing_dates))
print(date_comparison);write_table(date_comparison,file.path(summary_dir,"mortality_original_vs_rebuilt.csv"))
cfg$survival_data_object <- "cox_icd_all"
cfg$time_unit_is_years <- TRUE # Derived explicitly above, not guessed from magnitude.
cfg$endpoint_definition_verified <- isTRUE(endpoint_cfg$administrative_date_confirmed) &&
  isTRUE(endpoint_cfg$definitions_and_sources_confirmed) &&
  (!is.null(endpoint_cfg$loss_date_column) || isTRUE(endpoint_cfg$no_recorded_loss_date_confirmed))
# Matching an earlier score file does not establish that it is the manuscript's chosen final score.
saveRDS(list(config=endpoint_cfg,definitions=definitions,outcomes=outcomes),file.path(summary_dir,"endpoint_config.rds"))
writeLines(c("ICD source: supplied hospital inpatient file only; earliest recorded date within source.",
 "No primary-care/self-report/death-certificate disease diagnoses added automatically.",
 "Baseline diagnosis <= assessment: prevalent, excluded per outcome by module 01.",
 "Incident diagnosis: after baseline and <= death/loss/administrative censoring.",
 "Disease diagnosis on death date counted as incident when otherwise eligible.",
 "Time unit explicitly (end date - assessment date)/365.25 years.",
 "Missing ICD diagnosis dates dropped; missing disease records are not proof of no prior disease.",
 "The administrative end date was 30 November 2022.",
 "The outcome configuration specifies the source and censoring rules."),
 file.path(summary_dir,"summary_notes.txt"))
cat("\nCreated cox_icd_all and restored all 10 outcomes. Endpoint verified flag: ",
    cfg$endpoint_definition_verified,"\nsummary directory: ",summary_dir,"\n")
