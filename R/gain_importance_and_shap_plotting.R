xgboost_result <- readRDS(file.path(ORIGINAL_DATA_ROOT, "models/xgboost_result.rds"))
print(names(xgboost_result))
final_model <- xgboost_result$model
clinical_vars <- c("albumin", "creatinine", "glucose", "crp", "lymphocyte_pct", 
                   "mcv", "rdw", "alp", "wbc", "creatinine_umol", "crp_mg_dl", "lncrp")
protein_vars <- c(
  "ada2", "adamts13", "adamts16", "adgrg2", "adm", "ager", "agr2", 
  "apoe", "areg", "art3", "bag3", "bcam", "bcan", "brk1", "c7", "ca14", 
  "ca4", "calca", "cblif", "cd248", "cd34", "cdcp1", "ceacam5", "ceacam6", 
  "cela2a", "chad", "cndp1", "col24a1", "cpa2", "crh", "crisp3", "crtac1", 
  "cthrc1", "ctrc", "dcxr", "ddc", "dkk4", "dsg4", "eda2r", "egfr", "epha4", 
  "fap", "faslg", "fcrl1", "fgfbp1", "fgfbp2", "flt3", "fut3_fut5", "galnt5", 
  "galnt7", "gdf15", "gfap", "gp2", "gzma", "havcr1", "hgf", "hpgds", "icam3", 
  "icam5", "igfbp3", "igfbp7", "il1rl1", "il22", "il6", "itga2", "itgam", 
  "itgav", "izumo1", "kit", "klk3", "klk4", "krt19", "lcp1", "lrrn1", "lrtm2", 
  "ltbp2", "lto1", "mep1b", "mepe", "met", "mmp10", "mmp12", "mmp9", "ncan", 
  "nefl", "nppb", "ntf4", "ntprobnp", "ocln", "odam", "optc", "pepd", "prg3", 
  "prss8", "ptgr1", "ptn", "rbfox3", "reg3g", "ren", "scg2", "scg3", "scgb1a1", 
  "scgb3a1", "sdc4", "selenop", "sell", "sez6l", "sfrp1", "sftpd", "skap1", 
  "slitrk1", "slitrk2", "sost", "spock1", "spon1", "spp1", "tff3", "tnc", 
  "tnfrsf10b", "tnfrsf6b", "tnn", "tnr", "tpk1", "ttr", "txndc15", "vgf", 
  "wfdc2", "xg"
)
data_selected<- read.csv(file.path(ORIGINAL_DATA_ROOT, "multi_omics/data_for_Machine.csv"))
data_selected <- data_selected[complete.cases(data_selected$category), ]
metabo_vars <- colnames(data_selected)[149:183] 
all_features <- c(clinical_vars, protein_vars, metabo_vars)

if(!is.null(final_model$feature_names)) {
  var_imp <- xgb.importance(feature_names = final_model$feature_names, model = final_model)
} else {
  var_imp <- xgb.importance(feature_names = all_features, model = final_model)
}
load(file.path(ORIGINAL_DATA_ROOT, "multi_omics/.RData"))
