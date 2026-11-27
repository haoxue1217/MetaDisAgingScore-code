BioAge <-read.csv(file.path(ORIGINAL_DATA_ROOT, "biological_age/BioAge/ukbb_with_ba_complete.csv"))

cor_result <- cor.test(BioAge$Age, BioAge$kdm_biological_age)

p1 <- ggplot(BioAge, aes(x = Age, y = kdm_biological_age)) +

  geom_bin2d(bins = 100) + 
  scale_fill_viridis_c(option = "magma", name = "Density") +
  geom_smooth(method = "lm", color = "white", linetype = "dashed", size = 1) +

  geom_abline(slope = 1, intercept = 0, color = "grey50", linetype = "dotted") +
  labs(
    x = "Chronological Age (years)",
    y = "KDM Biological Age (years)",
    title = "Biological vs. Chronological Age Alignment"
  ) +

  annotate("text", x = min(BioAge$Age)+2, y = max(BioAge$kdm_biological_age)-2, 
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

p2 <- ggplot(BioAge, aes(x = kdm_biological_age, fill = category)) +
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
    x = "KDM Biological Age (years)",
    y = "Density",
    title = "Distribution of KDM Biological Age by Category"
  ) +
  theme_classic(base_size = 15) +
  theme(
    legend.position = c(0.85, 0.85),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid = element_blank()
  )

print(p2)

kruskal_test(Agegap_std ~ category, data = BioAge)

pairwise_results <- BioAge %>%
  wilcox_test(Agegap_std ~ category, p.adjust.method = "BH") %>%
  add_xy_position(x = "category")

group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)

plot_df <- BioAge
plot_df$category <- factor(plot_df$category, levels = c("NWMH", "MHO", "NWMO", "MUO"))

my_comparisons <- list(
  c("NWMH", "MHO"),
  c("NWMH", "NWMO"),
  c("NWMH", "MUO"),
  c("MHO", "NWMO"),
  c("MHO", "MUO"),
  c("NWMO", "MUO")
)

p1 <- ggplot(plot_df, aes(x = category, y = Agegap_std, fill = category)) +

  geom_violin(alpha = 0.5, color = NA, trim = TRUE) +

  geom_boxplot(width = 0.2, color = "black", outlier.shape = NA, alpha = 0.9) +

  geom_jitter(width = 0.1, size = 0.5, alpha = 0.2, color = "gray40") +

  scale_fill_manual(values = group_colors) +
  labs(
    title = "Comparison of BioAge Gap Across Metabolic Groups",
    subtitle = "Wilcoxon rank-sum test with BH correction",
    x = NULL, 
    y = "Standardized BioAge Gap (SD)"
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

BioAge$category <- relevel(factor(BioAge$category), ref = "NWMH")
model_nwmh <- lm(Agegap_std ~ category + Age + Gender + ethnicity + education + Smoke + Alcohol,data = BioAge)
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
    title = "Association between Metabolic Groups and BioAge Gap",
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
    title = "Adjusted Mean BioAge Gap by Group",
    y = "Adjusted Mean AgeGap (SD) [95% CI]",
    x = NULL
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  theme_classic(base_size = 14) +
  theme(legend.position = "none", plot.title = element_text(hjust = 0.5, face = "bold"))

print(p3)

BioAge <- merge(BioAge, 
                  data[, c("eid", "BMI", "sys_bp","dia_bp","p30750_i0","p30740_i0","p30870_i0","p30760_i0")], 
                  by = "eid", 
                  all.x = TRUE)
colnames(BioAge)[38:41]<- c("HbA1c","FBG","TG","HDL")

colnames(BioAge)[23]<-"BioAge"
cor_data <- BioAge %>%
  select(category, Age, BioAge, BMI, albumin, cmv, crp, alp, fvc, sbp, cholesterol, urea, creatinine, HbA1c, FBG, TG, HDL) %>%
  group_by(category) %>%
  summarise(across(everything(), list(mean = mean, sd = sd), .names = "{.col}_{.fn}"))

cor_matrix <- BioAge %>%
  select(Age, BioAge, BMI, albumin, cmv, crp, alp, fvc, sbp, cholesterol, urea, creatinine, HbA1c, FBG, TG, HDL) %>%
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
title("Correlation Matrix of BioAge with Metabolic Parameters", 
      line = 1, cex.main = 1.2)
