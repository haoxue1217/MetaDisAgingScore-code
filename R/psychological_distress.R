RDS4 <- fread(file.path(ORIGINAL_DATA_ROOT, "aging_phenotypes/mental_score/RDS4.csv"))

kruskal_test(RDS4 ~ category, data = RDS4)

pairwise_results <- RDS4 %>%
  wilcox_test(RDS4 ~ category, p.adjust.method = "BH") %>%
  add_xy_position(x = "category")

group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)

RDS4 <- RDS4[!is.na(RDS4$category), ]
plot_df <- RDS4
plot_df$category <- factor(plot_df$category, levels = c("NWMH", "MHO", "NWMO", "MUO"))

my_comparisons <- list(
  c("NWMH", "MHO"),
  c("NWMH", "NWMO"),
  c("NWMH", "MUO"),
  c("MHO", "NWMO"),
  c("MHO", "MUO"),
  c("NWMO", "MUO")
)

p1 <- ggplot(plot_df, aes(x = category, y = RDS4, fill = category)) +

  geom_violin(alpha = 0.5, color = NA, trim = TRUE) +
  
  geom_boxplot(width = 0.2, color = "black", outlier.shape = NA, alpha = 0.9)  +

  scale_fill_manual(values = group_colors) +
  labs(
    title = "Comparison of RDS4 Across Metabolic Groups",
    subtitle = "Wilcoxon rank-sum test with BH correction",
    x = NULL, 
    y = "Standardized TLT (SD)"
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

print(p1)

RDS4$category <- relevel(factor(RDS4$category), ref = "NWMH")
model_nwmh <- lm(RDS4 ~ category + Age + Sex + ethnicity + education + Smoke + Alcohol,data = RDS4)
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
    title = "Association between Metabolic Groups and RDS4",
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
y_min <- min(emm_df$lower.CL) - 0.1
y_max <- max(emm_df$upper.CL) + 0.1

y_breaks <- seq(round(y_min, 1), round(y_max, 1), by = 0.2)

p3 <- ggplot(emm_df, aes(x = category, y = emmean, color = category)) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.15, linewidth = 1) +
  geom_point(size = 4) +
  scale_color_manual(values = group_colors) +
  scale_y_continuous(
    limits = c(y_min, y_max),
    breaks = y_breaks,
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  
  labs(
    title = "Adjusted RDS4 by Group",
    y = "Adjusted Mean RDS4 (SD) [95% CI]",
    x = NULL
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray") +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none", 
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.text.y = element_text(size = 11),
    axis.text.x = element_text(size = 12, angle = 45, hjust = 1),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3)
  )

print(p3)
