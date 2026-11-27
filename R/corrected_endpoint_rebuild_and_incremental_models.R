Sys.setlocale("LC_ALL","English_United States.utf8")
run_analysis("longitudinal_setup", environment())
output_root <- file.path(OUTPUT_ROOT,"cox_models")
dir.create(output_root,showWarnings=FALSE)
root <- file.path(ORIGINAL_DATA_ROOT, "multi_omics")
cox_analysis <- read.csv(file.path(ORIGINAL_DATA_ROOT,"mdas/cox_analysis_MDAS_v2.csv"),check.names=FALSE)
imputed_data <- read.csv(file.path(root,"imputed_data.csv"),check.names=FALSE)
clean_file <- file.path(PROJECT_ROOT, "score_definitions/mdas_clean.rds")
def <- readRDS(clean_file);w <- def$weights[def$weights$Direction!=0,];features <- w$Feature
X <- as.matrix(imputed_data[,features,drop=FALSE]);mu <- def$feature_means[features];ss <- def$feature_sds[features]
Z <- matrix(0,nrow(X),ncol(X));v <- ss>0
Z[,v] <- sweep(sweep(X[,v,drop=FALSE],2,mu[v],"-"),2,ss[v],"/")
stopifnot(all(is.finite(Z)))
raw <- as.numeric(Z%*%w$Weight);int <- qnorm((rank(raw)-.5)/length(raw))
idx <- match(cox_analysis$eid,imputed_data$eid);stopifnot(!anyNA(idx))
cox_analysis$MDAS_clean <- raw[idx];cox_analysis$MDAS_clean_INT <- int[idx]

# Recover the EXACT previously used conventional risk measurements from saved
# model frames, avoiding fresh imputation, unit changes or different case selection.
old_file <- file.path(PROJECT_ROOT,"reference_models/01_longitudinal/Mortality_models_predictions.rds")
old <- readRDS(old_file)
mf <- old$fits$Traditional_MDAS$model;mc <- old$fits$Traditional_Clean$model
stopifnot(nrow(mf)==length(old$eid),identical(rownames(mf),rownames(mc)))
idx <- match(old$eid,cox_analysis$eid);stopifnot(!anyNA(idx))
stopifnot(max(abs(mf$MDAS_v2_INT-cox_analysis$MDAS_v2_INT[idx]))<1e-8,
          max(abs(mc$MDAS_clean_INT-cox_analysis$MDAS_clean_INT[idx]))<1e-8)
traditional_risk_data <- data.frame(eid=old$eid,
  mf[,c("BMI","SBP","DBP","HDL","TG","Glucose"),drop=FALSE])
cfg$risk_map <- c(BMI="BMI",SBP="SBP",DBP="DBP",HDL="HDL",TG="TG",Glucose="Glucose")
cfg$risk_data_object <- "traditional_risk_data"
endpoint_cfg <- list(admin_date="2022-11-30",administrative_date_confirmed=TRUE,
 definitions_and_sources_confirmed=TRUE,loss_date_column=NULL,
 no_recorded_loss_date_confirmed=TRUE,
 icd_file=file.path(ORIGINAL_DATA_ROOT, "clinical_endpoints/ICD10_date_inpatient_record_250307.csv"),
 original_score_reference=file.path(ORIGINAL_DATA_ROOT,"mdas/cox_analysis_MDAS_v2.csv"),clean_definition=clean_file)
run_analysis("outcome_definitions", environment())
cfg$score_version_verified <- TRUE
run_analysis("ethnicity_coding", environment())
cfg$bootstrap <- 500L;cfg$folds <- 5L

# Enforce participant-level cohort invariants before fitting.
check <- read.csv(file.path(output_root,"config/all_outcome_at_risk_followup.csv"))
expected <- c(Heart_failure=24691,MI=24535,Hypertension=22660,T2D=24341,Stroke=24695,
               COPD=24689,Dementia=24910,Cancer=23694,CKD=24780)
for(n in names(expected))stopifnot(check$N_at_risk[check$Outcome==n]==expected[[n]])
stopifnot(nrow(cox_icd_all)==24919,sum(cox_icd_all$status_death)==2739)
death <- as.Date(cox_icd_all$death_date);admin<-as.Date("2022-11-30")
after <- !is.na(death)&death>admin
stopifnot(sum(after)==568,all(cox_icd_all$status_death[after]==0),
 all(abs(cox_icd_all$time_cox[after]-as.numeric(admin-as.Date(cox_icd_all$assessment_date[after]))/365.25)<1e-10))
saveRDS(cox_icd_all,file.path(output_root,"analytic_cohort.rds"))
writeLines(c("All 568 participants dying after 2022-11-30 retained and administratively censored.",
             "No participants removed based on future death. Mortality events=2739 in full cohort.",
             "Disease-specific baseline exclusions were derived from inpatient records.",
             "Conventional measurements recovered unchanged from prior model frame; matched score values verified.",
             "No new score training, no replacement imputation, no change to omics or age-only analyses.",
             "Participant-level objects remain subject to cohort data access terms."),
           file.path(output_root,"cohort_methods.txt"))
run_analysis("conventional_prediction", environment())
capture.output(sessionInfo(),file=file.path(output_root,"sessionInfo.txt"))
writeLines("ALL TEN OUTCOMES COMPLETED",file.path(output_root,"RUN_COMPLETE.txt"))
