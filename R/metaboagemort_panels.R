MetaboAgeMort <- fread(file.path(ORIGINAL_DATA_ROOT, "metabolomic_clocks/MetaboAgeMort/MetaboAgeMort.csv"))
colnames(MetaboAgeMort)
summary(MetaboAgeMort$MetaboAgeMort_age)
summary(MetaboAgeMort$MetaboAgeMort_corrected)
summary(MetaboAgeMort$MetaboAgeMort_regCorrected)
summary(MetaboAgeMort$Agegap_corrected)

cor_result <- cor.test(MetaboAgeMort$Age, MetaboAgeMort$MetaboAgeMort_corrected)

p1 <- ggplot(MetaboAgeMort, aes(x = Age, y = MetaboAgeMort_corrected)) +

  geom_bin2d(bins = 100) + 
 scale_fill_gradientn(colors = c( "#d9f0a3", "#addd8e", "#31a354"), name = "Density") +
  geom_smooth(method = "lm", color = "white", linetype = "dashed", size = 1) +

  geom_abline(slope = 1, intercept = 0, color = "grey50", linetype = "dotted") +
  labs(
    x = "Chronological Age (years)",
    y = "MetaboAgeMort (years)",
    title = "Metabolic Age vs. Chronological Age Alignment"
  ) +

  annotate("text", x = min(MetaboAgeMort$Age)+2, y = max(MetaboAgeMort$MetaboAgeMort_corrected)-2, 
           label = paste0("Pearson's r = ", round(cor_result$estimate, 2), 
                          "\nP < 2.2e-16"),
           hjust = 0, size = 5, fontface = "italic") +
  theme_classic(base_size = 15) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.line = element_line(size = 0.8),
    text = element_text(family = "sans")
  )

print(p1)

p2 <- ggplot(MetaboAgeMort, aes(x = MetaboAgeMort_corrected, fill = category)) +
  geom_density(alpha = 0.6, color = NA) +
  geom_rug(aes(color = category), alpha = 0.1) +
  scale_fill_manual(values = c("NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62" )) +
  scale_color_manual(values = c("NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62" )) +
  labs(
    x = "MetaboAgeMort Age (years)",
    y = "Density",
    title = "Distribution of MetaboAgeMort Age by Category"
  ) +
  theme_classic(base_size = 15) +
  theme(
    legend.position = c(0.85, 0.85),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid = element_blank()
  )

print(p2)

kruskal_test(Agegap_corrected ~ category, data = MetaboAgeMort)

pairwise_results <- MetaboAgeMort %>%
  wilcox_test(Agegap_corrected ~ category, p.adjust.method = "BH") %>%
  add_xy_position(x = "category")

group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)

plot_df <- MetaboAgeMort
plot_df$category <- factor(plot_df$category, levels = c("NWMH", "MHO", "NWMO", "MUO"))

my_comparisons <- list(
  c("NWMH", "MHO"),
  c("NWMH", "NWMO"),
  c("NWMH", "MUO"),
  c("MHO", "NWMO"),
  c("MHO", "MUO"),
  c("NWMO", "MUO")
)

p1 <- ggplot(plot_df, aes(x = category, y = Agegap_corrected, fill = category)) +

  geom_violin(alpha = 0.5, color = NA, trim = TRUE) +

  geom_boxplot(width = 0.2, color = "black", outlier.shape = NA, alpha = 0.9) +

  geom_jitter(width = 0.1, size = 0.5, alpha = 0.2, color = "gray40") +

  scale_fill_manual(values = group_colors) +
  labs(
    title = "Comparison of MetaboAgeMort Age Gap Across Metabolic Groups",
    subtitle = "Wilcoxon rank-sum test with BH correction",
    x = NULL, 
    y = "Standardized MetaboAgeMort Age Gap (SD)"
  ) +

  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray30"),
    legend.position = "none",
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(face = "bold")
  ) +

  stat_compare_means(
    comparisons = my_comparisons,
    method = "wilcox.test",
    p.adjust.method = "BH",
    label = "p.signif",
    step.increase = 0.1,
    tip.length = 0.02,
    size = 4,
    hide.ns = FALSE
  )

# 
print(p1)

MetaboAgeMort$category <- relevel(factor(MetaboAgeMort$category), ref = "NWMH")
model_nwmh <- lm(Agegap_corrected ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,data = MetaboAgeMort)
tidy_results_nwmh <- broom::tidy(model_nwmh, conf.int = TRUE)
tidy_results_nwmh
res_df <- tidy(model_nwmh, conf.int = TRUE) %>%
  filter(grepl("category", term)) %>%
  mutate(
    term = gsub("category", "", term),
    term = factor(term, levels = c("MUO", "NWMO", "MHO"))
  )

ref_row <- data.frame(
  term = "NWMH", estimate = 0, std.error = 0, statistic = 0, 
  p.value = 1, conf.low = 0, conf.high = 0
)
plot_data <- bind_rows(ref_row, res_df)
plot_data$term <- factor(plot_data$term, levels = c("MUO", "NWMO", "MHO", "NWMH"))

plot_data$label <- ifelse(plot_data$term == "NWMH", "Reference",
                          sprintf("%.2f (%.2f, %.2f) P=%.3e", 
                                  plot_data$estimate, plot_data$conf.low, plot_data$conf.high, plot_data$p.value))

p2 <- ggplot(plot_data, aes(x = estimate, y = term, color = term)) +

  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +

  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2, linewidth = 0.8) +
  geom_point(size = 4, shape = 18) +

  geom_text(aes(label = label, x = max(conf.high) + 0.1), 
            hjust = 0, color = "black", size = 4) +

  scale_color_manual(values = group_colors) +
  scale_x_continuous(limits = c(min(plot_data$conf.low) - 0.1, max(plot_data$conf.high) + 1.2)) +

  labs(
    title = "Association between Metabolic Groups and MetaboAgeMort Age Gap",
    subtitle = "",
    x = "Beta Coefficient (95% CI)",
    y = NULL
  ) +

  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold"),
    axis.text.y = element_text(face = "bold", size = 12),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank()
  )

# 
print(p2)

emm_res <- emmeans(model_nwmh, ~ category)
emm_df <- as.data.frame(emm_res)

p3 <- ggplot(emm_df, aes(x = category, y = emmean, color = category)) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15, linewidth = 1) +
  geom_point(size = 4) +
  scale_color_manual(values = group_colors) +
  labs(
    title = "Adjusted Mean PAC Agegap by Group",
    y = "Adjusted Mean AgeGap (SD) [95% CI]",
    x = NULL
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  theme_classic(base_size = 14) +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face = "bold"))

print(p3)

MetaboAgeMort <- merge(MetaboAgeMort, 
                  data[, c("eid", "BMI", "sys_bp","dia_bp","p30750_i0","p30740_i0","p30870_i0","p30760_i0")], 
                  by = "eid", 
                  all.x = TRUE)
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

clinical_map <- c(
  "Age" = "Age", 
  "MetaboAgeMort_age" = "MetaboAge",
  "BMI" = "BMI",
  "sys_bp" = "SBP",
  "dia_bp" = "DBP",
  "p30750_i0" = "HbA1c",
  "p30740_i0" = "FBG",
  "p30870_i0" = "TG",
  "p30760_i0" = "HDL"
)
metabo_cols <- paste0(names(metabo_map), "_i0_log_std")
clinical_cols <- names(clinical_map)

cor_mat <- cor(MetaboAgeMort[, ..clinical_cols], 
               MetaboAgeMort[, ..metabo_cols], 
               use = "pairwise.complete.obs", 
               method = "pearson")

rownames(cor_mat) <- clinical_map[rownames(cor_mat)]

colnames(cor_mat) <- metabo_map[gsub("_i0_log_std", "", colnames(cor_mat))]

col_fun = colorRamp2(c(-0.4, 0, 0.4), c("#9ecae1", "white", "#993404"))
Heatmap(cor_mat, 
        name = "Pearson R", 
        col = col_fun,

        cluster_rows = TRUE, 
        cluster_columns = TRUE,

        column_names_gp = gpar(fontsize = 9, fontface = "italic"),
        row_names_gp = gpar(fontsize = 11, fontface = "bold"),
        column_names_rot = 45,

        border = TRUE,
        rect_gp = gpar(col = "grey90", lwd = 0.5),

        column_title = "Metabolites (Standardized Log-transformed)",
        row_title = "Clinical Indicators",
        cell_fun = function(j, i, x, y, width, height, fill) {
           if(abs(cor_mat[i, j]) > 0.2) grid.text("*", x, y)
         }
)
