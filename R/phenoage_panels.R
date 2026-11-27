cor_result <- cor.test(PhenoAge_clean$Age, PhenoAge_clean$PhenoAge)

p1 <- ggplot(PhenoAge_clean, aes(x = Age, y = PhenoAge)) +

  geom_bin2d(bins = 100) + 
  scale_fill_gradientn(colors = c( "#efedf5", "#bcbddc", "#756bb1"), name = "Density") +
  geom_smooth(method = "lm", color = "white", linetype = "dashed", size = 1) +

  geom_abline(slope = 1, intercept = 0, color = "grey50", linetype = "dotted") +
  labs(
    x = "Chronological Age (years)",
    y = "PhenoAge (years)",
    title = "Phenoage vs. Chronological Age Alignment"
  ) +

  annotate("text", x = min(PhenoAge_clean$Age)+2, y = max(PhenoAge_clean$PhenoAge)-2, 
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

p2_pheno_dist <- ggplot(PhenoAge_clean, aes(x = PhenoAge, fill = category)) +

  geom_density(alpha = 0.6, color = NA) +

  geom_rug(aes(color = category), alpha = 0.1) +

  scale_fill_manual(values = group_colors, name = "Metabolic Group") +
  scale_color_manual(values = group_colors, guide = "none") +
  
  labs(
    x = "PhenoAge (years)",
    y = "Density",
    title = "Distribution of PhenoAge by Metabolic Category"
  ) +

  theme_classic(base_size = 15) +
  theme(
    legend.position = c(0.85, 0.85),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid = element_blank()
  )

# 
print(p2_pheno_dist)
pdf("vlnplot_before.pdf", width = 7, height = 7)
print(p2_pheno_dist)
dev.off()

kruskal_test(PhenoAge_Gap ~ category, data = PhenoAge_clean)

pairwise_results <- PhenoAge_clean %>%
  wilcox_test(PhenoAge_Gap ~ category, p.adjust.method = "BH") %>%
  add_xy_position(x = "category")
my_comparisons <- list(
  c("NWMH", "MHO"), c("NWMH", "NWMO"), c("NWMH", "MUO"),
  c("MHO", "NWMO"), c("MHO", "MUO"), c("NWMO", "MUO")
)

p3_pheno_gap_violin <- ggplot(PhenoAge_clean, aes(x = category, y = PhenoAge_Gap, fill = category)) +

  geom_violin(alpha = 0.5, color = NA, trim = TRUE) +

  geom_boxplot(width = 0.2, color = "black", outlier.shape = NA, alpha = 0.9) +

  geom_jitter(width = 0.1, size = 0.5, alpha = 0.2, color = "gray40") +

  geom_hline(yintercept = 0, linetype = "dotted", color = "red", linewidth = 0.8) + 

  scale_fill_manual(values = group_colors) +
  labs(
    title = "PhenoAge Gap Across Metabolic Groups",
    subtitle = "Wilcoxon rank-sum test with BH correction",
    x = NULL,  
    y = "PhenoAge Gap (years)"
  ) +

  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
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
print(p3_pheno_gap_violin)

PhenoAge$category <- relevel(factor(PhenoAge$category), ref = "NWMH")
model_nwmh <- lm(PhenoAge ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,data = PhenoAge)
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
    title = "Association between Metabolic Groups and PhenoAge",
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
  scale_y_continuous(limits = c(40, 50), breaks = seq(40, 50, by = 2)) +
  labs(
    title = "Adjusted Mean PhenoAge by Group",
    y = "Adjusted Mean PhenoAge (years) [95% CI]",
    x = NULL
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 12),
    axis.title.y = element_text(size = 13, margin = margin(r = 10))
  )

print(p3)

PhenoAge <- merge(PhenoAge, 
                  data[, c("eid", "sys_bp","dia_bp","p30750_i0","p30740_i0","p30870_i0","p30760_i0")], 
                  by = "eid", 
                  all.x = TRUE)
colnames(PhenoAge)[27:30]<- c("HbA1c","FBG","TG","HDL")
PhenoAge <- merge(PhenoAge, 
                  data[, c("eid", "BMI")], 
                  by = "eid", 
                  all.x = TRUE)

cor_data <- PhenoAge %>%
  select(category, Age, PhenoAge, BMI, albumin, creatinine_umol, glucose, crp_mg_dl, lymphocyte_pct, mcv, rdw, alp, wbc, sys_bp, dia_bp, HbA1c, FBG, TG, HDL) %>%
  group_by(category) %>%
  summarise(across(everything(), list(mean = mean, sd = sd), .names = "{.col}_{.fn}"))

cor_matrix <- PhenoAge %>%
  select(Age, PhenoAge, BMI, albumin, creatinine_umol, glucose, crp_mg_dl, lymphocyte_pct, mcv, rdw, alp, wbc, sys_bp, dia_bp, HbA1c, FBG, TG, HDL) %>%
  cor(use = "pairwise.complete.obs")

corrplot(cor_matrix, 
         method = "color",
         type = "upper",
         col = colorRampPalette(c("#053061", "#2166AC", "#4393C3", 
                                 "#92C5DE", "#D1E5F0", "#F7F7F7",
                                 "#FDDBC7", "#F4A582", "#D6604D", 
                                 "#B2182B", "#67001F"))(200),
         tl.col = "black",
         tl.srt = 45,
         addCoef.col = "black",
         number.cex = 0.7,
         mar = c(0, 0, 2, 0))
title("Correlation Matrix of PhenoAge with Metabolic Parameters", 
      line = 1, cex.main = 1.2)

radar_data <- PhenoAge_clean %>%
  group_by(category) %>%
  summarise(
    mean_gap = mean(PhenoAge_Gap, na.rm = TRUE),
    sd_gap = sd(PhenoAge_Gap, na.rm = TRUE),
    prop_accel = mean(PhenoAge_Gap > 0, na.rm = TRUE),
    prop_dec = mean(PhenoAge_Gap < 0, na.rm = TRUE),
    q25 = quantile(PhenoAge_Gap, 0.25, na.rm = TRUE),
    q75 = quantile(PhenoAge_Gap, 0.75, na.rm = TRUE)
  ) %>%
  column_to_rownames("category") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("metric")

radar_scaled <- radar_data %>%
  mutate(across(-metric, ~ (.x - min(.x)) / (max(.x) - min(.x))))

radarchart(radar_scaled[, -1],
           axistype = 1,
           pcol = group_colors,
           pfcol = alpha(group_colors, 0.3),
           plwd = 2,
           plty = 1,
           cglcol = "grey",
           cglty = 1,
           axislabcol = "grey",
           caxislabels = seq(0, 1, 0.2),
           cglwd = 0.8,
           vlcex = 0.8)
legend("topright", 
       legend = names(group_colors),
       fill = alpha(group_colors, 0.3),
       border = group_colors,
       bty = "n",
       cex = 0.8)
title("PhenoAge Acceleration Patterns by Metabolic Phenotype", line = 2.5)
