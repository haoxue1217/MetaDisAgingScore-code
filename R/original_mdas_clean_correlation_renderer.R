cor_data <- cox_analysis %>%
  filter(!is.na(MDAS_v2_INT), !is.na(MDAS_clean_INT)) %>%
  mutate(category = factor(category, levels = c("NWMH", "MHO", "NWMO", "MUO")))

cor_val <- cor(cor_data$MDAS_v2_INT, cor_data$MDAS_clean_INT, use = "complete.obs")
group_colors <- c(
  "NWMH" = "#EED477",
  "MHO"  = "#8C9FCA",
  "NWMO" = "#F58383",
  "MUO"  = "#FB8C62"
)
p <- ggplot(cor_data, aes(x = MDAS_v2_INT, y = MDAS_clean_INT)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey60", linewidth = 0.6) +
  geom_hline(yintercept = 0, linetype = "dotted", color = "grey80", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "grey80", linewidth = 0.4) +
  geom_point(aes(color = category), alpha = 0.4, size = 0.6) +
  geom_smooth(method = "lm", color = "#E64B35", fill = "#E64B35", alpha = 0.1, linewidth = 1) +
  
  scale_color_manual(values = group_colors, name = "Metabolic Phenotype") +
  annotate("text", x = min(cor_data$MDAS_v2_INT, na.rm = TRUE) + 0.5,
           y = max(cor_data$MDAS_clean_INT, na.rm = TRUE) - 0.3,
           label = paste0("r = ", round(cor_val, 3)),
           size = 5, fontface = "bold", color = "#E64B35") +
  labs(
    title = "Sensitivity Analysis: MDAS v2 vs MDAS Clean",
    subtitle = "",
    x = "MDAS (INT)",
    y = "MDAS Clean (INT)",
    color = "Metabolic Phenotype"
  ) +
  theme_bw(base_size = 13) +
  theme(
    legend.position = c(0.12, 0.82),
    legend.background = element_rect(fill = "white", color = "grey80"),
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "grey40", hjust = 0.5)
  )

print(p)
ggsave(analysis_output("figures/sensitivity/mdas_clean_score_correlation.pdf"),p, width = 8, height = 8)
