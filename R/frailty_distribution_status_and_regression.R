kruskal_test(Frailty_score ~ category, data = frailty_no_list)

pairwise_results <- frailty_no_list %>%
  wilcox_test(Frailty_score ~ category, p.adjust.method = "BH") %>%
  add_xy_position(x = "category")

group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)

frailty_no_list <- frailty_no_list[!is.na(frailty_no_list$category), ]
plot_df <- frailty_no_list
plot_df$category <- factor(plot_df$category, levels = c("NWMH", "MHO", "NWMO", "MUO"))

my_comparisons <- list(
  c("NWMH", "MHO"),
  c("NWMH", "NWMO"),
  c("NWMH", "MUO"),
  c("MHO", "NWMO"),
  c("MHO", "MUO"),
  c("NWMO", "MUO")
)

p1 <- ggplot(plot_df, aes(x = category, y = Frailty_score, fill = category)) +

  geom_violin(alpha = 0.5, color = NA, trim = TRUE) +
  
  geom_boxplot(width = 0.2, color = "black", outlier.shape = NA, alpha = 0.9)  +

  scale_fill_manual(values = group_colors) +
  labs(
    title = "Comparison of Frailty Across Metabolic Groups",
    subtitle = "Wilcoxon rank-sum test with BH correction",
    x = NULL, 
    y = "Standardized Frailty (SD)"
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

frailty_no_list$category <- relevel(factor(frailty_no_list$category), ref = "NWMH")
model_nwmh <- lm(Frailty_score ~ category + Age + Sex + ethnicity + education + Smoke + Alcohol,data = frailty_no_list)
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
    title = "Association between Metabolic Groups and Frailty Scores",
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
    title = "Adjusted Frailty Scores by Group",
    y = "Adjusted Mean Frailty Scores (SD) [95% CI]",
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

frailty_summary <- frailty_no_list %>%
  group_by(category, Frailty_status) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(category) %>%
  mutate(
    total = sum(count),
    proportion = count / total,
    percentage = proportion * 100
  )

frailty_colors <- c( "Frail" = "#F5CBBF",  
  "Pre-frail" = "#D5EAED",   
  "Non-frail" = "#F4DBB2")

p1 <- ggplot(frailty_summary, aes(x = category, y = proportion, fill = Frailty_status)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  geom_text(aes(label = paste0(round(percentage, 1), "%")),
            position = position_stack(vjust = 0.5),
            size = 3.5, color = "black", fontface = "bold") +
  scale_fill_manual(values = frailty_colors) + 
  scale_y_continuous(labels = percent_format(),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(
    title = "",
    subtitle = "",
    x = "Metabolic Phenotype",
    y = "Proportion",
    caption = paste("Total sample size:", nrow(frailty_no_list))
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    legend.position = "right",
    axis.text.x = element_text(size = 12),
    panel.grid.major.y = element_line(color = "gray90"),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.x = element_blank()
  )

print(p1)

p3 <- ggplot(frailty_summary, aes(x = 2, y = percentage, fill = Frailty_status)) +
  geom_bar(stat = "identity", width = 1, color = "black") +
  geom_text(aes(label = paste0(round(percentage, 1), "%")),
            position = position_stack(vjust = 0.5),
            size = 4, color = "black") +
  coord_polar(theta = "y", start = 0) +
  xlim(0.5, 2.5) +
  facet_wrap(~ category, nrow = 2) +
  scale_fill_manual(values = frailty_colors, name = "Frailty Status") +
  labs(
    title = "Distribution of Frailty Status by Metabolic Phenotype",
    fill = "Frailty Status"
  ) +
  theme_void(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "bottom"
  )

print(p3)
