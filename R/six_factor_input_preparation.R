# Optional adapter for the corrected, previously fitted reference-model archive.
# Run: Rscript 00_prepare_inputs_from_reference_fits.R reference_archive analysis_inputs.rds
# This adapter does not reconstruct endpoints from raw hospital records.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2)stop('Provide a reference archive directory and output RDS')
outcomes <- c('Mortality','CKD','Heart_failure','T2D','COPD','Stroke','MI','Dementia','Hypertension','Cancer')
risk <- c('BMI','SBP','DBP','HDL','TG','Glucose')
inputs <- setNames(vector('list',length(outcomes)),outcomes)
for(o in outcomes) {
 old <- readRDS(file.path(args[1],paste0(o,'_models_predictions.rds')))
 fm <- old$fits$Traditional_MDAS;fc <- old$fits$Traditional_Clean
 stopifnot(identical(rownames(fm$model),rownames(fc$model)),identical(unname(fm$y),unname(fc$y)),
           length(old$eid)==nrow(fm$model),length(old$fold)==nrow(fm$model))
 a <- data.frame(eid=old$eid,fm$model[,risk,drop=FALSE],check.names=FALSE)
 a$MDAS_v2_INT <- fm$model$MDAS_v2_INT
 a$MDAS_clean_INT <- fc$model$MDAS_clean_INT
 a$.time <- fm$y[,1];a$.event <- as.numeric(fm$y[,2])
 inputs[[o]] <- list(data=a,fold=old$fold)
}
saveRDS(inputs,args[2])
