Sys.setlocale("LC_ALL","English_United States.utf8")

root <- PROJECT_ROOT
source_file <- file.path(ORIGINAL_DATA_ROOT, "multi_omics/data_for_Machine.csv")
cohort <- readRDS(file.path(root,"score_definitions/imputed_features.rds"))
f <- read.csv(file.path(root,"score_definitions/Saved_MDAS_feature_vectors.csv"))
headers <- names(fread(source_file,nrows=0))
stopifnot(all(c("eid","category",f$Feature)%in%headers))
d <- fread(source_file,select=unique(c("eid","category",intersect("Age",headers),f$Feature)))
stopifnot(!anyDuplicated(d$eid))
i <- match(cohort$eid,d$eid);stopifnot(!anyNA(i))
d <- as.data.frame(d[i])
stopifnot(identical(as.character(d$category),as.character(cohort$category)),identical(as.character(d$eid),as.character(cohort$eid)))
saveRDS(d,file.path(root,"omics_validation/observed_features.rds"))
write.csv(data.frame(Feature=f$Feature,Block=f$Block,Missing_N=vapply(d[,f$Feature],function(x)sum(is.na(x)),0L)),
          file.path(root,"omics_validation/feature_missingness_summary.csv"),row.names=FALSE)
cat("Observed feature values recovered for",nrow(d),"participants. No imputation performed.\n")
