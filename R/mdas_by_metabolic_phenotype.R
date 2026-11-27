p <- ggplot(data = plot_data, aes(x = category, y = MDAS_v2_INT, fill = category)) +
  geom_half_violin(side = "r", alpha = 0.6, color = NA, trim = TRUE, scale = "width", 
                   width = 0.6, position = position_nudge(x = 0.05)) +
  geom_boxplot(width = 0.12, outlier.shape = NA, alpha = 0.95, 
               color = "black", linewidth = 0.6, 
               position = position_nudge(x = -0.08)) +
  geom_text(data = letter_data,
            aes(x = category, y = y_position, label = letter),
            size = 5.5, fontface = "bold", color = "black", inherit.aes = FALSE) +
  scale_fill_manual(values = group_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(
    y = "MDAS (INT)",
    x = NULL, 
    title = "MDAS v2 by Metabolic Phenotype",
    subtitle = ""
  ) +
  theme_classic(base_size = 14) +
  theme(
    text = element_text(family = "serif"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.8),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16, margin = margin(b=8)),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40", margin = margin(b=15)),
    axis.title.y = element_text(face = "bold", size = 13, margin = margin(r=10)),
    axis.text.x = element_text(face = "bold", size = 12, color = "black"),
    axis.text.y = element_text(size = 11, color = "black"),
    legend.position = "none"
  )

print(p)
ggsave(analysis_output("multi_omics/MDAS_v2_categories.pdf"), p, width = 8, height = 8)
