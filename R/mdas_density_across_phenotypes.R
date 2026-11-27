imputed_data <- imputed_data %>%
  left_join(
    cox_analysis %>% select(eid, mdas_v2, MDAS_v2_INT),
    by = "eid"
  )
imputed_data <- imputed_data %>%
  mutate(category = factor(category, levels = c("NWMH", "MHO", "NWMO", "MUO")))
group_colors <- c(
  "NWMH" = "#EED477",  
  "MHO"  = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO"  = "#FB8C62"    
)

mean_data <- imputed_data %>%
  group_by(category) %>%
  summarise(grp_mean = mean(MDAS_v2_INT, na.rm = TRUE), .groups = 'drop')

p_density <- ggplot(imputed_data, aes(x = MDAS_v2_INT, fill = category)) +
  geom_vline(xintercept = 0, color = "#D32F2F", linetype = "solid", linewidth = 0.8, alpha = 0.8) +
  geom_density(aes(color = category), alpha = 0.6, linewidth = 0.8) +
  geom_vline(data = mean_data, aes(xintercept = grp_mean, color = category), 
             linetype = "dashed", linewidth = 0.9, alpha = 0.9) +
  scale_fill_manual(values = group_colors) +
  scale_color_manual(values = group_colors) +
  facet_wrap(~ category, ncol = 1) + 
  labs(
    title = "Distribution of MDAS",
    subtitle = "", 
    x = "MDAS",
    y = "Density"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16, margin = margin(b = 8)),
    plot.subtitle = element_text(hjust = 0.5, color = "white", size = 11, margin = margin(b = 15)),
    strip.background = element_rect(fill = "grey95", color = "black", linewidth = 1),
    strip.text = element_text(face = "bold", size = 13, color = "black"),
    panel.border = element_rect(color = "black", linewidth = 1),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(), 
    axis.text = element_text(color = "black", size = 12),
    axis.title.x = element_text(face = "bold", margin = margin(t = 12)),
    axis.title.y = element_text(face = "bold", margin = margin(r = 12)),
    plot.margin = margin(t = 15, r = 20, b = 15, l = 15)
  )

print(p_density)
ggsave(analysis_output("mdas/MDAS2_Distribution.pdf"), p_density, width = 5, height = 8)
