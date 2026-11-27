var_imp <- merge(var_imp, 
                 direction_df[, .(Feature, Overall)], 
                 by = "Feature", all.x = TRUE)

var_imp[is.na(Overall), Overall := 0]

var_imp$Signed_Gain <- var_imp$Gain * var_imp$Overall

calculate_mdas_v2 <- function(data, features, importance_df) {
  score_data <- copy(data)
  setDT(score_data)

  feature_weights <- importance_df[Feature %in% features & Overall != 0, 
                                    .(Feature, Signed_Gain)]
  
  total_abs_gain <- sum(abs(feature_weights$Signed_Gain))
  feature_weights[, weight := Signed_Gain / total_abs_gain]
  
  for(feat in feature_weights$Feature) {
    mean_val <- mean(score_data[[feat]], na.rm = TRUE)
    sd_val <- sd(score_data[[feat]], na.rm = TRUE)
    
    if(sd_val > 0) {
      score_data[, paste0(feat, "_z") := (get(feat) - mean_val) / sd_val]
    } else {
      score_data[, paste0(feat, "_z") := 0]
    }
    
    w <- feature_weights[Feature == feat, weight]
    score_data[, paste0(feat, "_w") := get(paste0(feat, "_z")) * w]
  }
  
  weighted_cols <- paste0(feature_weights$Feature, "_w")
  score_data[, mdas_v2 := rowSums(.SD, na.rm = TRUE), .SDcols = weighted_cols]
  
  return(score_data[, .(eid, mdas_v2)])
}

mdas_v2_scores <- calculate_mdas_v2(
  data = imputed_data,
  features = var_imp[Overall != 0, Feature],
  importance_df = var_imp
)

imputed_data <- merge(imputed_data, mdas_v2_scores, by = "eid", all.x = TRUE)

inv_normal_transform <- function(x) {
  qnorm((rank(x, na.last = "keep") - 0.5) / sum(!is.na(x)))
}

imputed_data$MDAS_v2_INT <- inv_normal_transform(imputed_data$mdas_v2)

cox_analysis <- cox_analysis %>%
  left_join(imputed_data %>% select(eid, mdas_v2, MDAS_v2_INT), by = "eid")

pac_data <- fread(file.path(ORIGINAL_DATA_ROOT, "proteomic_clocks/pro_PAC.csv"))
metabo_data <- fread(file.path(ORIGINAL_DATA_ROOT, "metabolomic_clocks/MetaboAgeMort/MetaboAgeMort.csv"))
pheno_data <- fread(file.path(ORIGINAL_DATA_ROOT, "biological_age/PhenoAge/PhenoAge_complete.csv"))

cox_analysis <- cox_analysis %>%

  left_join(pac_data %>% select(eid, age_gap) %>% rename(PAC_gap = age_gap), by = "eid") %>%

  left_join(metabo_data %>% select(eid, Agegap_corrected) %>% rename(MetaboAge_gap = Agegap_corrected), by = "eid") %>%

  left_join(pheno_data %>% select(eid, PhenoAge), by = "eid") %>%
  mutate(PhenoAge_gap = PhenoAge - Age)

cox_analysis <- cox_analysis %>%
  mutate(
    PhenoAge_INT = inv_normal_transform(PhenoAge_gap),
    PAC_INT = inv_normal_transform(PAC_gap),
    MetaboAge_INT = inv_normal_transform(MetaboAge_gap)
  )
