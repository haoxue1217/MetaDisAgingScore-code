GoldBioAge <- read.csv(file.path(ORIGINAL_DATA_ROOT, "biological_age/GoldBioAge/GoldBioAge.csv"))
GoldBioAge <- GoldBioAge[!is.na(GoldBioAge$GOLD_BioAge), ]
GoldBioAge <- GoldBioAge[!is.na(GoldBioAge$category), ]

cor_result <- cor.test(GoldBioAge$Age, GoldBioAge$GOLD_BioAge)

p1 <- ggplot(GoldBioAge, aes(x = Age, y = GOLD_BioAge)) +

  geom_bin2d(bins = 100) + 
  scale_fill_viridis_c(option = "plasma", name = "Density") +
  geom_smooth(method = "lm", color = "white", linetype = "dashed", size = 1) +

  geom_abline(slope = 1, intercept = 0, color = "grey50", linetype = "dotted") +
  labs(
    x = "Chronological Age (years)",
    y = "GoldBioAge (years)",
    title = "GoldBioAge vs. Chronological Age Alignment"
  ) +

  annotate("text", x = min(GoldBioAge$Age)+2, y = max(GoldBioAge$GOLD_BioAge)-2, 
           label = paste0("Pearson's r = ", round(cor_result$estimate, 2), 
                          "\nP < 2.2e-16"),
           hjust = 0, size = 5, fontface = "italic") +
  ylim(0, 100) +
  theme_classic(base_size = 15) +
  theme(
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.line = element_line(size = 0.8),
    text = element_text(family = "sans")
  )

print(p1)

p2_pheno_dist <- ggplot(GoldBioAge, aes(x = GOLD_BioAge, fill = category)) +

  geom_density(alpha = 0.6, color = NA) +

  geom_rug(aes(color = category), alpha = 0.1) +

  scale_fill_manual(values = group_colors, name = "Metabolic Group") +
  scale_color_manual(values = group_colors, guide = "none") +
  
  labs(
    x = "GoldBioAge (years)",
    y = "Density",
    title = "Distribution of GoldBioAge by Metabolic Category"
  ) +

  theme_classic(base_size = 15) +
  theme(
    legend.position = c(0.85, 0.85),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid = element_blank()
  )

pdf(analysis_output("gold_bioage_by_phenotype.pdf"), width = 7, height = 7)
print(p2_pheno_dist)
dev.off()

colnames(GoldBioAge)[20] <-"Sex"

kruskal_test(BioAgeDiff ~ category, data = GoldBioAge)

pairwise_results <- GoldBioAge %>%
  wilcox_test(BioAgeDiff ~ category, p.adjust.method = "BH") %>%
  add_xy_position(x = "category")
my_comparisons <- list(
  c("NWMH", "MHO"), c("NWMH", "NWMO"), c("NWMH", "MUO"),
  c("MHO", "NWMO"), c("MHO", "MUO"), c("NWMO", "MUO")
)

group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)

plot_df <- GoldBioAge
plot_df$category <- factor(plot_df$category, levels = c("NWMH", "MHO", "NWMO", "MUO"))

p1 <- ggplot(plot_df, aes(x = category, y = BioAgeDiff, fill = category)) +

  geom_violin(alpha = 0.5, color = NA, trim = TRUE) +

  geom_boxplot(width = 0.2, color = "black", outlier.shape = NA, alpha = 0.9) +

  scale_fill_manual(values = group_colors) +

  labs(
    title = "Comparison of GoldBioAge Age Gap Across Metabolic Groups",
    subtitle = "Wilcoxon rank-sum test with BH correction",
    x = NULL, 
    y = "Standardized GoldBioAge Age Gap (SD)"
  ) +

  coord_cartesian(ylim = c(-25, 100)) +

  stat_compare_means(
    comparisons = my_comparisons,
    method = "wilcox.test",
    p.adjust.method = "BH",
    label = "p.signif",
    y.position = c(60, 70, 80, 50, 60, 70),
    tip.length = 0.01,
    size = 4
  ) +

  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray30"),
    legend.position = "none",
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(face = "bold")
  )

print(p1)

GoldBioAge$category <- relevel(factor(GoldBioAge$category), ref = "NWMH")
model_nwmh <- lm(GOLD_BioAge ~ category + Age + Sex + ethnicity + education + Smoke + Alcohol,data = GoldBioAge)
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
    title = "Association between Metabolic Groups and GoldBioAge",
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

emm_df <- data.frame(
  category = c("NWMH", "MHO", "MUO", "NWMO"),
  emmean = c(54.41, 55.86, 57.98, 56.26),
  lower.CL = c(54.35, 55.80, 57.91, 56.15),
  upper.CL = c(54.48, 55.92, 58.04, 56.36)
)

group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)

p3 <- ggplot(emm_df, aes(x = category, y = emmean, color = category)) +

  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.25,
    linewidth = 1.2,
    alpha = 0.8
  ) +
  geom_point(size = 4)  +

  geom_hline(
    yintercept = mean(emm_df$emmean),
    linetype = "dashed",
    color = "gray40",
    linewidth = 0.8
  ) +

  scale_color_manual(values = group_colors) +
  scale_y_continuous(
    limits = c(53, 59),
    breaks = seq(53, 59, by = 1),
    expand = c(0, 0)
  ) +

  labs(
    title = "Adjusted Mean GoldBioAge by Metabolic Group",
    subtitle = "",
    y = "GoldBioAge (years)",
    x = NULL
  ) +

  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40", size = 12),
    axis.text = element_text(color = "black", size = 12),
    axis.title.y = element_text(margin = margin(r = 10), size = 13),
    axis.line = element_line(linewidth = 0.8),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3)
  )

print(p3)

colnames(GoldBioAge)
colnames(GoldBioAge)[16:19]<- c("HbA1c","FBG","TG","HDL")

cor_data <- GoldBioAge %>%
  select(category, Age, GOLD_BioAge, BMI, albumin, ggt,creat, glucose_mmol, lymph, mcv, rdw, alp, wbc, sys_bp, dia_bp, HbA1c, FBG, TG, HDL) %>%
  group_by(category) %>%
  summarise(across(everything(), list(mean = mean, sd = sd), .names = "{.col}_{.fn}"))

cor_matrix <-  GoldBioAge %>%
  select(Age, GOLD_BioAge, BMI, albumin, ggt,creat, glucose_mmol, lymph, mcv, rdw, alp, wbc, sys_bp, dia_bp, HbA1c, FBG, TG, HDL) %>%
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
title("Correlation Matrix of GoldBioAge with Metabolic Parameters", 
      line = 1, cex.main = 1.2)
