beta_rs174548 <- 1.380e-02
beta_rs964184 <- 3.014e-02 
beta_rs113408695 <- 3.181e-02
final_df$wGRS <- (beta_rs174548 * final_df$rs174548_G) + 
                 (beta_rs964184 * final_df$rs964184_G) + 
                 (beta_rs113408695 * final_df$rs113408695_C)

final_df$wGRS_std <- scale(final_df$wGRS)
merge <- merge %>%
  select(-any_of(c("wGRS", "wGRS_std", "crp", "creatinine"))) %>%
  left_join(final_df %>% select(eid, wGRS, wGRS_std), by = "eid")
metabo_map <- c(
  "p23431" = "VLDL-Diam", "p23449" = "Linoleic", "p23451" = "Ratio Omega3/FA",
  "p23454" = "Ratio MUFA/FA", "p23456" = "Ratio LA/FA", "p23460" = "Alanine",
  "p23463" = "Histidine", "p23466" = "Leucine", "p23467" = "Valine",
  "p23468" = "Phenylala", "p23469" = "Tyrosine", "p23470" = "Glucose",
  "p23472" = "Pyruvate", "p23473" = "Citrate", "p23474" = "3-OHB",
  "p23475" = "Acetate", "p23476" = "Acetoacet", "p23477" = "Acetone",
  "p23478" = "Creatinine", "p23479" = "Albumin", "p23480" = "GlycA",
  "p23494" = "VLDL-TG", "p23556" = "HDL-FC", "p23573" = "S-HDL-TL",
  "p23576" = "S-HDL-CE", "p23593" = "L-VLDL-TG%", "p23604" = "XS-VLDL-PL%",
  "p23609" = "IDL-PL%", "p23611" = "IDL-CE%", "p23618" = "L-LDL-TG%",
  "p23623" = "M-LDL-TG%", "p23624" = "S-LDL-PL%", "p23627" = "S-LDL-FC%",
  "p23631" = "XL-HDL-CE%", "p23647" = "S-HDL-FC%"
)
protein_cols <- colnames(merge)[14:141]
metabo_cols <- paste0(names(metabo_map), "_i0")
clinical_cols <- c("metabolic_aging_score", "crp_mg_dl", "creatinine_umol", "albumin", "glucose", "wbc")
target_vars <- c(clinical_cols, protein_cols, metabo_cols)
target_vars <- intersect(target_vars, colnames(merge))

cor_results <- lapply(target_vars, function(var) {
  y_vec <- as.numeric(merge[[var]])
  x_vec <- merge$wGRS_std
  if (sum(!is.na(y_vec)) < 3) {
    return(NULL)
  }
  
  tryCatch({
    test <- cor.test(x_vec, y_vec, method = "pearson", use = "complete.obs")
    data.frame(
      Variable = var,
      Correlation = test$estimate,
      P_value = test$p.value,
      stringsAsFactors = FALSE
    )
  }, error = function(e) return(NULL)) 
})

cor_df <- do.call(rbind, cor_results)

cor_df$Significance <- cut(cor_df$P_value, 
                           breaks = c(-Inf, 0.001, 0.01, 0.05, Inf), 
                           labels = c("***", "**", "*", "ns"))

plot_data_clean <- cor_df %>%
  filter(P_value < 0.01 & abs(Correlation) > 0.02) %>% 
  mutate(Clean_Name = case_when(
    sub("_i0", "", Variable) %in% names(metabo_map) ~ metabo_map[sub("_i0", "", Variable)],
    Variable == "metabolic_aging_score" ~ "MetaboAging Score",
    Variable == "crp_mg_dl" ~ "CRP",
    Variable == "creatinine_umol" ~ "Creatinine",
    TRUE ~ Variable
  )) %>%
  arrange(Correlation) %>%
  mutate(id = row_number())

n_obs <- nrow(plot_data_clean)
plot_data_clean$angle <- 90 - 360 * (plot_data_clean$id - 0.5) / n_obs
plot_data_clean$hjust <- ifelse(plot_data_clean$angle < -90, 1, 0)
plot_data_clean$angle <- ifelse(plot_data_clean$angle < -90, plot_data_clean$angle + 180, plot_data_clean$angle)
max_cor <- max(abs(plot_data_clean$Correlation))
y_min <- -max_cor * 1.8 
label_offset <- max_cor * 0.1 

p_refined <- ggplot(plot_data_clean, aes(x = id, y = Correlation, fill = Correlation)) +
  geom_bar(stat = "identity", width = 0.7, alpha = 0.95) +
  geom_text(aes(label = Significance, 
                y = Correlation + ifelse(Correlation >= 0, label_offset*0.2, -label_offset*0.2)), 
            size = 5, fontface = "bold", family = "serif") +
  geom_text(aes(x = id, y = max_cor + label_offset, label = Clean_Name, 
                angle = angle, hjust = hjust), 
            size = 4, color = "black", fontface = "plain", family = "serif", inherit.aes = FALSE) +
  scale_fill_gradient2(low = "#4DBBD5", mid = "white", high = "#E64B35", midpoint = 0) + 
  
  coord_polar(start = 0) +
  ylim(y_min, max_cor + label_offset * 3) + 
  
  theme_void(base_size = 14) +
  labs(title = "Genetic Multi-omics Profile of Metabolic Aging",
       subtitle = paste("P < 0.01 & |r| > 0.02 | N =", n_obs),
       fill = "Pearson r") +
  theme(
    text = element_text(family = "serif"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 18, margin = ggplot2::margin(t = 20)), 
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "grey40", margin = ggplot2::margin(b = 20)),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11),
    legend.text = element_text(size = 10),
    plot.margin = ggplot2::margin(10, 10, 10, 10) 
  )

print(p_refined)
