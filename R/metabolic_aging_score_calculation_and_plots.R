data$p23599_i0<-data$p23511_i0/data$p23510_i0
aging_metabolites <- data.frame(
  biomarker = c(
    "Acetate", "Acetone", "Ala", "Albumin", "bOHbutyrate", "Citrate", 
    "Creatinine", "Gln", "Glucose", "Gly", "GlycA", "HDL_FC_pct",
    "His", "IDL_CE_pct_C", "IDL_FC_pct_C", "IDL_PL_pct", "L_HDL_FC_pct",
    "L_LDL_PL_pct", "L_VLDL_FC_pct", "LA_pct", "Lactate", "LDL_CE_pct_C",
    "LDL_FC_pct_C", "LDL_size", "Leu", "M_LDL_FC_by_CE", "M_LDL_PL_pct",
    "Omega_3", "Phe", "PUFA_by_MUFA", "PUFA_pct", "S_HDL_CE", 
    "S_HDL_FC_by_CE", "S_HDL_FC_pct", "S_LDL_CE_pct", "S_VLDL_FC_by_CE",
    "S_VLDL_FC_pct_C", "S_VLDL_PL_pct", "Tyr", "Unsaturation", "Val",
    "VLDL_size", "XL_HDL_FC", "XL_HDL_FC_by_CE", "XL_VLDL_TG", 
    "XS_VLDL_CE_pct_C", "XS_VLDL_FC", "XS_VLDL_FC_pct", "XS_VLDL_FC_pct_C",
    "XS_VLDL_PL_pct", "XXL_VLDL_CE", "XXL_VLDL_P", "XXL_VLDL_PL_pct", 
    "XXL_VLDL_TG"
  ),
  coefficient = c(
    0.012169975, 0.068687162, 0.030631013, -0.167035082, 0.029351189, 0.043744968,
    0.101878801, 0.10114811, 0.107436655, -0.100755112, 0.222055042, 0.009910572,
    -0.073692868, -0.001241763, 0.013514891, 0.007074812, 0.015725635,
    -0.005995051, 0.023751273, -0.199388443, 0.044840994, -3.71e-16,
    0.021563454, -0.037008483, -0.157350532, -0.00645453, -0.005025525,
    -0.093173951, 0.049580331, -0.116120616, -0.008088456, -0.022109116,
    -0.000421352, 0.008277993, -0.069105648, -0.020295532, -0.005385203,
    -0.138814123, 0.111694338, -0.043778464, -0.061438518, -0.039662007,
    0.042511652, -0.006608133, -0.177474425, -0.026375053, 0.018829034,
    0.113848643, 0.121860666, 0.001655741, -0.081548536, -0.014155641,
    0.019347473, -0.002281508
  ),
  field_id = c(
    "23475", "23477", "23460", "23479", "23474", "23473", "23478", "23461", 
    "23470", "23462", "23480", "23422/23426", "23463", "23527/23526", "23528/23526", 
    "23609", "23637", "23614", "23592", "23456", "23471", NA, NA, "23432", 
    "23466", "23542/23541", "23619", "23444", "23468", "23458", "23453", 
    "23576", "23577/23576", "23647", "23626", "23514/23513", NA, "23599", 
    "23469", "23443", "23467", "23431", "23556", "23556/23555", "23494", 
    NA, "23521", "23607", NA, "23604", "23485", "23481", "23579", "23487"
  ),
  stringsAsFactors = FALSE
)

field_mapping <- c(
  "23475" = "p23475_i0", # Acetate
  "23477" = "p23477_i0", # Acetone
  "23460" = "p23460_i0", # Ala
  "23479" = "p23479_i0", # Albumin
  "23474" = "p23474_i0", # bOHbutyrate
  "23473" = "p23473_i0", # Citrate
  "23478" = "p23478_i0", # Creatinine
  "23461" = "p23461_i0", # Gln
  "23470" = "p23470_i0", # Glucose
  "23462" = "p23462_i0", # Gly
  "23480" = "p23480_i0", # GlycA
  "23422" = "p23422_i0", # Free Cholesterol in HDL
  "23426" = "p23426_i0", # Total Lipids in HDL
  "23463" = "p23463_i0", # His
  "23527" = "p23527_i0", # Cholesteryl Esters in IDL
  "23526" = "p23526_i0", # Total Cholesterol in IDL
  "23528" = "p23528_i0", # Free Cholesterol in IDL
  "23609" = "p23609_i0", # IDL_PL_pct
  "23637" = "p23637_i0", # L_HDL_FC_pct
  "23614" = "p23614_i0", # L_LDL_PL_pct
  "23592" = "p23592_i0", # L_VLDL_FC_pct
  "23456" = "p23456_i0", # LA_pct
  "23471" = "p23471_i0", # Lactate
  "23432" = "p23432_i0", # LDL_size
  "23466" = "p23466_i0", # Leu
  "23542" = "p23542_i0", # Free Cholesterol in Medium LDL
  "23541" = "p23541_i0", # Cholesteryl Esters in Medium LDL
  "23619" = "p23619_i0", # M_LDL_PL_pct
  "23444" = "p23444_i0", # Omega_3
  "23468" = "p23468_i0", # Phe
  "23458" = "p23458_i0", # PUFA_by_MUFA
  "23453" = "p23453_i0", # PUFA_pct
  "23576" = "p23576_i0", # S_HDL_CE
  "23577" = "p23577_i0", # Free Cholesterol in Small HDL
  "23647" = "p23647_i0", # S_HDL_FC_pct
  "23626" = "p23626_i0", # S_LDL_CE_pct
  "23514" = "p23514_i0", # Free Cholesterol in Small VLDL
  "23513" = "p23513_i0", # Cholesteryl Esters in Small VLDL
  "23599" = "p23599_i0", # S_VLDL_PL_pct
  "23469" = "p23469_i0", # Tyr
  "23443" = "p23443_i0", # Unsaturation
  "23467" = "p23467_i0", # Val
  "23431" = "p23431_i0", # VLDL_size
  "23556" = "p23556_i0", # XL_HDL_FC
  "23555" = "p23555_i0", # Cholesteryl Esters in Very Large HDL
  "23494" = "p23494_i0", # XL_VLDL_TG
  "23521" = "p23521_i0", # XS_VLDL_FC
  "23607" = "p23607_i0", # XS_VLDL_FC_pct
  "23604" = "p23604_i0", # XS_VLDL_PL_pct
  "23485" = "p23485_i0", # XXL_VLDL_CE
  "23481" = "p23481_i0", # XXL_VLDL_P
  "23579" = "p23579_i0", # XXL_VLDL_PL_pct
  "23487" = "p23487_i0"  # XXL_VLDL_TG
)

extract_base_data <- function() {
  base_data <- data.frame(eid = data$eid)

  for(field_id in names(field_mapping)) {
    col_name <- field_mapping[field_id]
    if(col_name %in% colnames(data)) {
      base_data[[col_name]] <- data[[col_name]]
    } else {
      base_data[[col_name]] <- NA
      cat("Warning: field_id", field_id, "not found in data\n")
    }
  }
  
  return(base_data)
}

calculate_derived_metrics <- function(base_data) {
  derived_data <- data.frame(eid = base_data$eid)
  
  # HDL_FC_pct = Free Cholesterol in HDL / Total Lipids in HDL × 100%
  if(all(c("p23422_i0", "p23426_i0") %in% colnames(base_data))) {
    derived_data$HDL_FC_pct <- (base_data$p23422_i0 / base_data$p23426_i0) * 100
  }
  
  # IDL_CE_pct_C = Cholesteryl Esters in IDL / Total Cholesterol in IDL × 100%
  if(all(c("p23527_i0", "p23526_i0") %in% colnames(base_data))) {
    derived_data$IDL_CE_pct_C <- (base_data$p23527_i0 / base_data$p23526_i0) * 100
  }
  
  # IDL_FC_pct_C = Free Cholesterol in IDL / Total Cholesterol in IDL × 100%
  if(all(c("p23528_i0", "p23526_i0") %in% colnames(base_data))) {
    derived_data$IDL_FC_pct_C <- (base_data$p23528_i0 / base_data$p23526_i0) * 100
  }
  
  # M_LDL_FC_by_CE = Free Cholesterol in Medium LDL / Cholesteryl Esters in Medium LDL
  if(all(c("p23542_i0", "p23541_i0") %in% colnames(base_data))) {
    derived_data$M_LDL_FC_by_CE <- base_data$p23542_i0 / base_data$p23541_i0
  }
  
  # S_HDL_FC_by_CE = Free Cholesterol in Small HDL / Cholesteryl Esters in Small HDL
  if(all(c("p23577_i0", "p23576_i0") %in% colnames(base_data))) {
    derived_data$S_HDL_FC_by_CE <- base_data$p23577_i0 / base_data$p23576_i0
  }
  
  # S_VLDL_FC_by_CE = Free Cholesterol in Small VLDL / Cholesteryl Esters in Small VLDL
  if(all(c("p23514_i0", "p23513_i0") %in% colnames(base_data))) {
    derived_data$S_VLDL_FC_by_CE <- base_data$p23514_i0 / base_data$p23513_i0
  }
  
  # XL_HDL_FC_by_CE = Free Cholesterol in Very Large HDL / Cholesteryl Esters in Very Large HDL
  if(all(c("p23556_i0", "p23555_i0") %in% colnames(base_data))) {
    derived_data$XL_HDL_FC_by_CE <- base_data$p23556_i0 / base_data$p23555_i0
  }
  
  return(derived_data)
}
base_data <- extract_base_data()
derived_data <- calculate_derived_metrics(base_data)

aging_data <- base_data
for(col in colnames(derived_data)[-1]) {
  aging_data[[col]] <- derived_data[[col]]
}

base_data <- extract_base_data()
derived_data <- calculate_derived_metrics(base_data)

aging_data <- base_data
for(col in colnames(derived_data)[-1]) {
  aging_data[[col]] <- derived_data[[col]]
}
na_counts <- colSums(!is.na(aging_data))
print(sort(na_counts))

aging_data_complete <- aging_data[complete.cases(aging_data), ]

calculate_metabolic_aging_score_proper <- function(data) {
    metabolite_coefficients <- list(
        "p23475_i0" = 0.012169975, "p23477_i0" = 0.068687162, "p23460_i0" = 0.030631013,
        "p23479_i0" = -0.167035082, "p23474_i0" = 0.029351189, "p23473_i0" = 0.043744968,
        "p23478_i0" = 0.101878801, "p23461_i0" = 0.10114811, "p23470_i0" = 0.107436655,
        "p23462_i0" = -0.100755112, "p23480_i0" = 0.222055042, "HDL_FC_pct" = 0.009910572,
        "p23463_i0" = -0.073692868, "IDL_CE_pct_C" = -0.001241763, "IDL_FC_pct_C" = 0.013514891,
        "p23609_i0" = 0.007074812, "p23637_i0" = 0.015725635, "p23614_i0" = -0.005995051,
        "p23592_i0" = 0.023751273, "p23456_i0" = -0.199388443, "p23471_i0" = 0.044840994,
        "p23432_i0" = -0.037008483, "p23466_i0" = -0.157350532, "M_LDL_FC_by_CE" = -0.00645453,
        "p23619_i0" = -0.005025525, "p23444_i0" = -0.093173951, "p23468_i0" = 0.049580331,
        "p23458_i0" = -0.116120616, "p23453_i0" = -0.008088456, "p23576_i0" = -0.022109116,
        "S_HDL_FC_by_CE" = -0.000421352, "p23647_i0" = 0.008277993, "p23626_i0" = -0.069105648,
        "S_VLDL_FC_by_CE" = -0.020295532, "p23599_i0" = -0.138814123, "p23469_i0" = 0.111694338,
        "p23443_i0" = -0.043778464, "p23467_i0" = -0.061438518, "p23431_i0" = -0.039662007,
        "p23556_i0" = 0.042511652, "XL_HDL_FC_by_CE" = -0.006608133, "p23494_i0" = -0.177474425,
        "p23521_i0" = 0.018829034, "p23607_i0" = 0.113848643, "p23604_i0" = 0.001655741,
        "p23485_i0" = -0.081548536, "p23481_i0" = -0.014155641, "p23579_i0" = 0.019347473,
        "p23487_i0" = -0.002281508
    )

    available_metabolites <- c()
    
    for(metabolite in names(metabolite_coefficients)) {
        if(metabolite %in% colnames(data)) {
            values <- data[[metabolite]]

            if(sum(!is.na(values)) > 1) {
                sd_val <- sd(values, na.rm = TRUE)
                if(!is.na(sd_val) && sd_val > 0) {
                    available_metabolites <- c(available_metabolites, metabolite)
                } else {
                }
            } else {
            }
        } else {
        }
    }

    standardized_data <- data.frame(eid = data$eid)
    
    for(metabolite in available_metabolites) {
        values <- data[[metabolite]]
        mean_val <- mean(values, na.rm = TRUE)
        sd_val <- sd(values, na.rm = TRUE)
        standardized_data[[metabolite]] <- (values - mean_val) / sd_val
    }

    result <- data.frame(eid = data$eid)
    result$Metabolic_Aging_Score <- 0
    result$Metabolites_Used <- length(available_metabolites)
    
    for(metabolite in available_metabolites) {
        coefficient <- metabolite_coefficients[[metabolite]]
        z_values <- standardized_data[[metabolite]]
        result$Metabolic_Aging_Score <- result$Metabolic_Aging_Score + (z_values * coefficient)
    }
    
    return(result)
}

metabolic_aging_results_proper <- calculate_metabolic_aging_score_proper(aging_data_complete)
aging_data_complete <- aging_data_complete %>%
   left_join(metabolic_aging_results_proper[, c("eid", "Metabolic_Aging_Score", "Metabolites_Used")], by = "eid") %>%
   left_join(data[, c("eid", "category")], by = "eid")

plot_data <- aging_data_complete %>%
  filter(category %in% c("MUO", "MHO", "NWMO", "NWMH")) %>%
  mutate(category = factor(category, levels = c("NWMH", "MHO", "NWMO", "MUO")))

table(plot_data$category)

kruskal_test(Metabolic_Aging_Score ~ category, data = plot_data)

pairwise_results <- plot_data %>%
  wilcox_test(Metabolic_Aging_Score ~ category, p.adjust.method = "BH") %>%
  add_xy_position(x = "category")

plot_df <- as.data.frame(plot_data)
group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)
p <- ggplot(plot_data, aes(x = category, 
                         y = Metabolic_Aging_Score, 
                         fill = category)) +
    geom_boxplot(width = 0.6, alpha = 0.8, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.3, size = 1, color = "gray30") +
    scale_fill_manual(values = group_colors) +
    labs(
        title = "Metabolic Aging Score Comparison Across Metabolic Groups",
        x = "Metabolic Group",
        y = "Metabolic Aging Score"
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

aging_data_complete <- merge(plot_data, 
                     covariate_subset, 
                     by = "eid", 
                     all.x = TRUE) 

aging_data_complete$ethnicity <- factor(aging_data_complete$ethnicity)
aging_data_complete$education <- factor(aging_data_complete$education)
aging_data_complete$Smoke <- factor(aging_data_complete$Smoke)
aging_data_complete$Alcohol <- factor(aging_data_complete$Alcohol)
aging_data_complete$Gender <- factor(aging_data_complete$Gender)
aging_data_complete <- merge(aging_data_complete, 
                             data[, c("eid", "Age")], 
                             by = "eid", 
                             all.x = TRUE)

aging_data_complete$category <- relevel(factor(aging_data_complete$category), ref = "NWMH")
model_nwmh <- lm(Metabolic_Aging_Score ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,data = aging_data_complete)
tidy_results_nwmh <- broom::tidy(model_nwmh, conf.int = TRUE)
tidy_results_nwmh

aging_data_complete$category <- relevel(factor(aging_data_complete$category), ref = "MHO")
model_mho <- lm(Metabolic_Aging_Score ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,data = aging_data_complete)
tidy_results_mho <- broom::tidy(model_mho, conf.int = TRUE)
tidy_results_mho

adjusted_means <- emmeans(model, ~ category)
pairs(adjusted_means)

write.csv(aging_data_complete,analysis_output("metabolomic_clocks/metabolic_aging_score/aging_data_complete.csv"),row.names = FALSE)
name_map <- c(
  "Age" = "Age",
  "Metabolic_Aging_Score" = "Metabolic Aging Score",
  "BMI" = "BMI", "sys_bp" = "SBP", "dia_bp" = "DBP", "HbA1c" = "HbA1c", "FBG" = "FBG", "TG" = "TG", "HDL" = "HDL",
  "p23475_i0" = "Acetate", "p23477_i0" = "Acetone", "p23460_i0" = "Ala",
  "p23479_i0" = "Albumin", "p23474_i0" = "bOHbutyrate", "p23473_i0" = "Citrate",
  "p23478_i0" = "Creatinine", "p23461_i0" = "Gln", "p23470_i0" = "Glucose",
  "p23462_i0" = "Gly", "p23480_i0" = "GlycA", "p23422_i0" = "Free Chol in HDL",
  "p23426_i0" = "Total Lipids in HDL", "p23463_i0" = "His", "p23527_i0" = "CE in IDL",
  "p23526_i0" = "Total Chol in IDL", "p23528_i0" = "Free Chol in IDL", "p23609_i0" = "IDL_PL_pct",
  "p23637_i0" = "L_HDL_FC_pct", "p23614_i0" = "L_LDL_PL_pct", "p23592_i0" = "L_VLDL_FC_pct",
  "p23456_i0" = "LA_pct", "p23471_i0" = "Lactate", "p23432_i0" = "LDL_size",
  "p23466_i0" = "Leu", "p23542_i0" = "Free Chol in M-LDL", "p23541_i0" = "CE in M-LDL",
  "p23619_i0" = "M_LDL_PL_pct", "p23444_i0" = "Omega_3", "p23468_i0" = "Phe",
  "p23458_i0" = "PUFA_by_MUFA", "p23453_i0" = "PUFA_pct", "p23576_i0" = "S_HDL_CE",
  "p23577_i0" = "Free Chol in S-HDL", "p23647_i0" = "S_HDL_FC_pct", "p23626_i0" = "S_LDL_CE_pct",
  "p23514_i0" = "Free Chol in S-VLDL", "p23513_i0" = "CE in S-VLDL", "p23599_i0" = "S_VLDL_PL_pct",
  "p23469_i0" = "Tyr", "p23443_i0" = "Unsaturation", "p23467_i0" = "Val",
  "p23431_i0" = "VLDL_size", "p23556_i0" = "XL_HDL_FC", "p23555_i0" = "CE in XL-HDL",
  "p23494_i0" = "XL_VLDL_TG", "p23521_i0" = "XS_VLDL_FC", "p23607_i0" = "XS_VLDL_FC_pct",
  "p23604_i0" = "XS_VLDL_PL_pct", "p23485_i0" = "XXL_VLDL_CE", "p23481_i0" = "XXL_VLDL_P",
  "p23579_i0" = "XXL_VLDL_PL_pct", "p23487_i0" = "XXL_VLDL_TG"
)
target_cols <- names(name_map)
valid_cols <- intersect(target_cols, colnames(aging_data_complete))

priority_vars <- c("Age", "Metabolic_Aging_Score")
other_vars <- setdiff(valid_cols, priority_vars)

cor_others <- cor(aging_data_complete[, ..other_vars], use = "pairwise.complete.obs")

dist_others <- as.dist(1 - cor_others)
hc_others <- hclust(dist_others, method = "complete")
ordered_others <- hc_others$labels[hc_others$order]
final_order_ids <- c(priority_vars, ordered_others)
final_sub_data <- aging_data_complete[, ..final_order_ids]
cor_matrix <- cor(final_sub_data, use = "pairwise.complete.obs")

final_names <- ifelse(colnames(cor_matrix) %in% names(name_map), 
                      name_map[colnames(cor_matrix)], 
                      colnames(cor_matrix))

rownames(cor_matrix) <- final_names
colnames(cor_matrix) <- final_names

pheatmap(cor_matrix,
         color = colorRampPalette(c("#8C9FCA", "white", "#F58383"))(100),
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         border_color = NA,
         fontsize_row = 7,
         fontsize_col = 7,
         angle_col = 45,
         main = "",

         gaps_row = 2,
         gaps_col = 2
)
