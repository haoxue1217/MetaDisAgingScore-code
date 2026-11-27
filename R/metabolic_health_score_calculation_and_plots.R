metabohealth_metabolites <- c(
  "acace" = "p23476_i0",      # Acetoacetate
  "alb" = "p23479_i0",        # Albumin
  "glc" = "p23470_i0",        # Glucose
  "gp" = "p23480_i0",         # Glycoprotein acetyls
  "his" = "p23463_i0",        # Histidine
  "ile" = "p23465_i0",        # Isoleucine
  "lac" = "p23471_i0",        # Lactate
  "leu" = "p23466_i0",        # Leucine
  "phe" = "p23468_i0",        # Phenylalanine
  "pufa_fa" = "p23453_i0",    # PUFA/FA
  "s_hdl_l" = "p23573_i0",    # Small HDL lipids
  "val" = "p23467_i0",        # Valine
  "vldl_d" = "p23431_i0",     # VLDL diameter
  "xxl_vldl_l" = "p23482_i0"  # XXL VLDL lipids
)

metabohealth_data <- data.frame(eid = data$eid,category = data$category)

for(metabolite in names(metabohealth_metabolites)) {
  field_id <- metabohealth_metabolites[metabolite]
  if(field_id %in% colnames(data)) {
    metabohealth_data[[metabolite]] <- data[[field_id]]
  } else {
    metabohealth_data[[metabolite]] <- NA
  }
}
print(colSums(!is.na(metabohealth_data)))
metabohealth_complete <- metabohealth_data[complete.cases(metabohealth_data), ]

summary(metabohealth_complete$acace)
metabohealth_log <- metabohealth_complete
for(metabolite in names(metabohealth_metabolites)) {

  metabohealth_log[[metabolite]] <- log(pmax(metabohealth_log[[metabolite]], 1e-10))
}

calculate_z_scores <- function(data) {
  z_data <- data.frame(eid = data$eid)
  
  for(metabolite in names(metabohealth_metabolites)) {
    values <- data[[metabolite]]
    mean_val <- mean(values, na.rm = TRUE)
    sd_val <- sd(values, na.rm = TRUE)
    z_data[[paste0("z_", metabolite)]] <- (values - mean_val) / sd_val
  }
  
  return(z_data)
}

metabohealth_z <- calculate_z_scores(metabohealth_log)

coefficients <- c(
  z_xxl_vldl_l = log(0.80),    # ln(0.80)
  z_s_hdl_l = log(0.87),       # ln(0.87) 
  z_vldl_d = log(0.85),        # ln(0.85)
  z_pufa_fa = log(0.78),       # ln(0.78)
  z_glc = log(1.16),           # ln(1.16)
  z_lac = log(1.06),           # ln(1.06)
  z_his = log(0.93),           # ln(0.93)
  z_ile = log(1.23),           # ln(1.23)
  z_leu = log(0.82),           # ln(0.82)
  z_val = log(0.87),           # ln(0.87)
  z_phe = log(1.13),           # ln(1.13)
  z_acace = log(1.08),         # ln(1.08)
  z_alb = log(0.89),           # ln(0.89)
  z_gp = log(1.32)             # ln(1.32)
)

calculate_metabohealth <- function(z_data) {
  metabohealth_scores <- data.frame(eid = z_data$eid)

  for(term in names(coefficients)) {
    if(term %in% colnames(z_data)) {
      metabohealth_scores[[term]] <- z_data[[term]] * coefficients[term]
    } else {
      metabohealth_scores[[term]] <- NA
    }
  }

  score_columns <- names(coefficients)
  available_columns <- score_columns[score_columns %in% colnames(metabohealth_scores)]
  
  metabohealth_scores$MetaboHealth <- rowSums(
    metabohealth_scores[, available_columns], 
    na.rm = FALSE
  )
  
  return(metabohealth_scores)
}
metabohealth_scores <- calculate_metabohealth(metabohealth_z)

metabohealth_complete <- merge(metabohealth_complete, 
                              metabohealth_scores[, c("eid", "MetaboHealth")], 
                              by = "eid", all.x = TRUE)

plot_data <- metabohealth_complete %>%
  filter(category %in% c("MUO", "MHO", "NWMO", "NWMH")) %>%
  mutate(category = factor(category, levels = c("NWMH", "MHO", "NWMO", "MUO")))

table(plot_data$category)
##NWMH:31845/MHO:45413/NWMO:6180/MUO:33143 

kruskal_test(MetaboHealth ~ category, data = plot_data)

pairwise_results <- plot_data %>%
  wilcox_test(MetaboHealth ~ category, p.adjust.method = "BH") %>%
  add_xy_position(x = "category")
group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)

p <- ggplot(plot_data, aes(x = category, 
                         y = MetaboHealth, 
                         fill = category)) +
    geom_boxplot(width = 0.6, alpha = 0.8, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.3, size = 1, color = "gray30") +
    scale_fill_manual(values = group_colors) +
    labs(
        title = "MetaboHealth Score Comparison Across Metabolic Groups",
        x = "Metabolic Group",
        y = "MetaboHealth Score"
    ) +
    theme_minimal(base_size = 14) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1)
    ) +

    stat_compare_means(
      comparisons = list(
        c("NWMH", "MHO"),
        c("NWMH", "NWMO"),
        c("NWMH", "MUO"),
        c("MHO", "NWMO"),
        c("MHO", "MUO"),
        c("NWMO", "MUO")
      ),
      method = "wilcox",
      label = "p.signif",
      tip.length = 0.01,
      size = 5,
      step.increase = 0.08
    )

print(p)

Covatiate <- data %>%
  dplyr::select(eid, starts_with("Age"),starts_with("p31"),starts_with("21000_all"),starts_with("p54_i0"),starts_with("p6138_i0"),starts_with("p22032_i0"),starts_with("p20116_i0"),starts_with("p20117_i0"))

Covatiate$ethnicity <- ifelse(Covatiate$`21000_all` %in% c(-1, -3), NA, Covatiate$`21000_all`)
table(Covatiate$ethnicity, useNA = "ifany")

Covatiate$ethnicity <- with(Covatiate, ifelse(is.na(ethnicity), NA, ifelse(ethnicity %in% c(1, 1001, 1002, 1003), 1, 2)))
table(Covatiate$ethnicity, useNA = "ifany")

#table(Covatiate$education, useNA = "ifany")
Covatiate$education <- Covatiate$`p6138_i0`
Covatiate <- Covatiate %>%
  mutate(education = case_when(
    !is.na(education) & education %in% c("[3]", "[2]", "[4]", "[3, 4]", "[2, 3]", "[2, 3, 4]", "[2, 4]",
                                         "[2, 5]","[5]","[3, 4, 5]","[3, 5]","[4, 5]","[2, 3, 5]",
                                         "[2, 3, 4, 5]","[2, 3, 4, 5, 6]","[2, 3, 4, 6]", "[2, 3, 5, 6]","[2,3,6]",
                                         "[2, 4, 5, 6]","[2, 4, 6]","[2,5,6]","[2, 6]","[3, 4, 5, 6]","[3, 4, 6]",
                                         "[3, 5, 6]","[3, 6]","[4, 5, 6]","[4, 6]","[5,6]","[6]",
                                         "[2, 4, 5]"   ) ~ 0L,
    !is.na(education) & education %in% c("[-3]", "[-7]") ~ NA_real_,
    is.na(education) ~ NA_real_,  
    TRUE ~ 1L
  ))
table(Covatiate$education, useNA = "ifany")

Covatiate$Smoke <- ifelse(Covatiate$`p20116_i0` %in% c(-1, -3), NA, Covatiate$`p20116_i0`)
table(Covatiate$Smoke, useNA = "ifany")
Covatiate$Alcohol <- ifelse(Covatiate$`p20117_i0` %in% c(-1, -3), NA, Covatiate$`p20117_i0`)
table(Covatiate$Alcohol, useNA = "ifany")

Covatiate$Gender <- ifelse(Covatiate$p31 == 1, "Male", "Female")

covariate_cols <- c("eid", "ethnicity", "education", "Smoke", "Alcohol", "Gender")
covariate_subset <- Covatiate[, ..covariate_cols]

metabohealth_complete <- merge(plot_data, 
                     covariate_subset, 
                     by = "eid", 
                     all.x = TRUE) 

metabohealth_complete$ethnicity <- factor(metabohealth_complete$ethnicity)
metabohealth_complete$education <- factor(metabohealth_complete$education)
metabohealth_complete$Smoke <- factor(metabohealth_complete$Smoke)
metabohealth_complete$Alcohol <- factor(metabohealth_complete$Alcohol)
metabohealth_complete$Gender <- factor(metabohealth_complete$Gender)
metabohealth_complete <- merge(metabohealth_complete, 
                             data[, c("eid", "Age")], 
                             by = "eid", 
                             all.x = TRUE)

metabohealth_complete$category <- relevel(factor(metabohealth_complete$category), ref = "NWMH")
model_nwmh <- lm(MetaboHealth ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,
                 data = metabohealth_complete)
tidy_results_nwmh <- broom::tidy(model_nwmh, conf.int = TRUE)
tidy_results_nwmh

metabohealth_complete$category <- relevel(factor(metabohealth_complete$category), ref = "MHO")
model_mho <- lm(MetaboHealth ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,
                 data = metabohealth_complete)
tidy_results_mho <- broom::tidy(model_mho, conf.int = TRUE)
tidy_results_mho

adjusted_means <- emmeans(model, ~ category)
pairs(adjusted_means)

write.csv(metabohealth_complete,analysis_output("metabolomic_clocks/metabohealth/metabohealth_complete.csv"),row.names = FALSE)

name_map_v2 <- c(
  "Age" = "Age",
  "MetaboHealth" = "MetaboHealth Score",
  "acace" = "Acetoacetate",
  "alb" = "Albumin",
  "glc" = "Glucose",
  "gp" = "Glycoprotein",
  "his" = "Histidine",
  "ile" = "Isoleucine",
  "lac" = "Lactate",
  "leu" = "Leucine",
  "phe" = "Phenylalanine",
  "pufa_fa" = "PUFA/FA ratio",
  "s_hdl_l" = "Small HDL Lipids",
  "val" = "Valine",
  "vldl_d" = "VLDL Diameter",
  "xxl_vldl_l" = "Extra-large VLDL Lipids",
  "education" = "Education",
  "Smoke" = "Smoking",
  "Alcohol" = "Alcohol Consumption",
  "Gender" = "Gender",
  "ethnicity" = "Ethnicity"
)
plot_data <- metabohealth_complete %>%
  mutate(Gender = as.numeric(as.factor(Gender))) %>%
  select(Age, MetaboHealth, education, Smoke, Alcohol, Gender, ethnicity, 
         acace, alb, glc, gp, his, ile, lac, leu, phe, pufa_fa, s_hdl_l, val, vldl_d, xxl_vldl_l)

priority_vars <- c("Age", "MetaboHealth")
other_vars <- setdiff(colnames(plot_data), priority_vars)

cor_others <- cor(plot_data[, other_vars], use = "pairwise.complete.obs")
dist_others <- as.dist(1 - abs(cor_others))
hc_others <- hclust(dist_others, method = "complete")
ordered_others <- hc_others$labels[hc_others$order]

final_order <- c(priority_vars, ordered_others)
final_cor_matrix <- cor(plot_data[, final_order], use = "pairwise.complete.obs")

new_labels <- ifelse(colnames(final_cor_matrix) %in% names(name_map_v2),
                     name_map_v2[colnames(final_cor_matrix)],
                     colnames(final_cor_matrix))
rownames(final_cor_matrix) <- new_labels
colnames(final_cor_matrix) <- new_labels

pheatmap(final_cor_matrix,
         color = colorRampPalette(c("#4575b4", "white", "#d73027"))(100),
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         border_color = "grey95",
         main = "MetaboHealth & Clinical Correlation Heatmap",
         fontsize_row = 9,
         fontsize_col = 9,
         angle_col = 45,
         gaps_row = 2,
         gaps_col = 2,
         display_numbers = FALSE
)
