metabolites1 <- c(
  "Age",
  "p23431_i0",    # Average diameter for VLDL particles
  "p23449_i0",    # Linoleic acid
  "p23451_i0",    # Ratio of omega-3 fatty acids to total fatty acids
  "p23454_i0",    # Ratio of monounsaturated fatty acids to total fatty acids
  "p23456_i0",    # Ratio of linoleic acid to total fatty acids
  "p23460_i0",    # Alanine
  "p23463_i0",    # Histidine
  "p23466_i0",    # Leucine
  "p23467_i0",    # Valine
  "p23468_i0",    # Phenylalanine
  "p23469_i0",    # Tyrosine
  "p23470_i0",    # Glucose
  "p23472_i0",    # Pyruvate
  "p23473_i0",    # Citrate
  "p23474_i0",    # 3-Hydroxybutyrate
  "p23475_i0",    # Acetate
  "p23476_i0",    # Acetoacetate
  "p23477_i0",    # Acetone
  "p23478_i0",    # Creatinine
  "p23479_i0",    # Albumin
  "p23480_i0",    # Glycoprotein acetyls
  "p23494_i0",    # Triglycerides in very large VLDL
  "p23556_i0",    # Free cholesterol in very large HDL
  "p23573_i0",    # Total lipids in small HDL
  "p23576_i0",    # Cholesteryl esters in small HDL
  "p23593_i0",    # Triglycerides to total lipids ratio in large VLDL
  "p23604_i0",    # Phospholipids to total lipids ratio in very small VLDL
  "p23609_i0",    # Phospholipids to total lipids ratio in IDL
  "p23611_i0",    # Cholesteryl esters to total lipids ratio in IDL
  "p23618_i0",    # Triglycerides to total lipids ratio in large LDL
  "p23623_i0",    # Triglycerides to total lipids ratio in medium LDL
  "p23624_i0",    # Phospholipids to total lipids ratio in small LDL
  "p23627_i0",    # Free cholesterol to total lipids ratio in small LDL
  "p23631_i0",    # Cholesteryl esters to total lipids ratio in very large HDL
  "p23647_i0"     # Free cholesterol to total lipids ratio in small HDL
)

weights <- c(
  0.096630, 
-0.042853, 
-0.095444, 
-0.270218, 
0.055855, 
-0.186557, 
0.019525, 
-0.016779, 
-0.071978, 
-0.079661, 
0.037781, 
0.065474, 
0.082497, 
0.013142, 
-0.057192, 
0.060319, 
0.015139,
0.000664, 
0.031093, 
0.094777, 
-0.066562, 
0.224532, 
-0.114985, 
0.002427, 
-0.142922, 
0.031527, 
-0.022566, 
0.028942, 
0.067321, 
0.057180, 
0.241849, 
-0.008525, 
-0.019941, 
0.109706, 
0.026571, 
0.055281     # p23647_i0
)
data$Sex<-data$p31
metabolic1_data <- data %>%
  select(
    eid,
    category,
    Sex,
    all_of(metabolites1)
  )

metabolic_columns <- metabolites1[-1]

log_transform_metabolites <- function(data, columns) {
  for(col in columns) {

    data[[paste0(col, "_log")]] <- log(data[[col]] + 1)
  }
  return(data)
}

metabolic1_data <- log_transform_metabolites(metabolic1_data, metabolic_columns)

log_columns <- paste0(metabolic_columns, "_log")
for(i in 1:length(log_columns)) {
  col_name <- log_columns[i]

  current_col <- metabolic1_data[[col_name]]
  median_val <- median(current_col, na.rm = TRUE)
  current_col_filled <- ifelse(is.na(current_col), median_val, current_col)

  metabolic1_data[[paste0(col_name, "_std")]] <- scale(current_col_filled)
}

std_columns <- paste0(log_columns, "_std")

metabolic1_data$MetaboAgeMort_score <- weights[1] * metabolic1_data$Age

for(i in 1:length(std_columns)) {
  metabolic1_data$MetaboAgeMort_score <- metabolic1_data$MetaboAgeMort_score + 
    metabolic1_data[[std_columns[i]]] * weights[i + 1]
}
summary(metabolic1_data$MetaboAgeMort_score)

calculate_metaboage_correct <- function(metabo_score) {
  shape_param <- 0.135368
  rate_param <- 5.86e-06
  base_age <- (1/shape_param) * log(1 - (shape_param/rate_param) * log(0.5))
  metabo_age <- base_age + metabo_score / shape_param
  return(metabo_age)
}

metabolic1_data$MetaboAgeMort_age <- calculate_metaboage_correct(metabolic1_data$MetaboAgeMort_score)
summary(metabolic1_data$MetaboAgeMort_age)

metabolic1_data$Agegap<-metabolic1_data$MetaboAgeMort_age-metabolic1_data$Age
plot_data <- metabolic1_data %>%
  filter(category %in% c("MUO", "MHO", "NWMO", "NWMH")) %>%
  mutate(category = factor(category, levels = c("NWMH", "MHO", "NWMO", "MUO")))

table(plot_data$category)

kruskal_test(Agegap ~ category, data = plot_data)

pairwise_results <- plot_data %>%
  wilcox_test(Agegap ~ category, p.adjust.method = "BH") %>%
  add_xy_position(x = "category")

plot_df <- as.data.frame(plot_data)
group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)
p <- ggplot(plot_df, aes(x = category, 
                         y = Agegap, 
                         fill = category)) +
    geom_boxplot(width = 0.6, alpha = 0.8, outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.3, size = 1, color = "gray30") +
    scale_fill_manual(values = group_colors) +
  scale_y_continuous(
    limits = c(40, 80),
    breaks = seq(40, 80, by = 10)
  ) +
    labs(
        title = "Agegap Comparison Across Metabolic Groups",
        x = "Metabolic Group",
        y = "Agegap (MetaboAgeMort - Chronological Age)"
    ) +
    theme_minimal(base_size = 14) +
    theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1)
    )+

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

me_Mort_data <- merge(plot_data, 
                     covariate_subset, 
                     by = "eid", 
                     all.x = TRUE) 

me_Mort_data[, `:=`(
  ethnicity = factor(ethnicity),
  education = factor(education),
  Smoke = factor(Smoke),
  Alcohol = factor(Alcohol),
  Gender = factor(Gender)
)]

me_Mort_data[, category := relevel(factor(category), ref = "NWMH")]
model <- lm(MetaboAgeMort_score ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,
            data = me_Mort_data)
tidy_results <- tidy(model, conf.int = TRUE)
tidy_results

me_Mort_data[, category := relevel(factor(category), ref = "MHO")]
model <- lm(MetaboAgeMort_score ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,
            data = me_Mort_data)
tidy_results <- tidy(model, conf.int = TRUE)
tidy_results

adjusted_means <- emmeans(model, ~ category)
pairs(adjusted_means)

me_Mort_data[, category := relevel(factor(category), ref = "NWMH")]
model <- lm(Agegap ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,
            data = me_Mort_data)
tidy_results <- tidy(model, conf.int = TRUE)
tidy_results

adjusted_means <- emmeans(model, ~ category)
pairs(adjusted_means)

vif(model)

me_Mort_data[, category := relevel(factor(category), ref = "MHO")]
model <- lm(Agegap ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,
            data = me_Mort_data)
tidy_results <- tidy(model, conf.int = TRUE)
tidy_results

adjusted_means <- emmeans(model, ~ category)
pairs(adjusted_means)

write.csv(me_Mort_data,Sys.getenv("MDAS_METABOAGE_OUTPUT"),row.names = FALSE)
