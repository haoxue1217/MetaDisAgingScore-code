plot_data <- analysis_data %>%
  filter(category %in% c("NWMH", "NWMO")) %>%
  select(category, MDAS_v2_INT, PhenoAge_INT, PAC_INT, MetaboAge_INT) %>%
  pivot_longer(cols = -category, names_to = "Clock", values_to = "Score") %>%
  mutate(
    Clock = case_when(
      Clock == "MDAS_v2_INT" ~ "MDAS v2",
      Clock == "PhenoAge_INT" ~ "PhenoAge",
      Clock == "PAC_INT" ~ "PAC",
      Clock == "MetaboAge_INT" ~ "MetaboAgeMort"
    ),
    Clock = factor(Clock, levels = c("MDAS v2", "PhenoAge", "PAC", "MetaboAgeMort"))
  )
mean_data <- plot_data %>%
  group_by(Clock, category) %>%
  summarise(grp_mean = mean(Score, na.rm = TRUE), .groups = 'drop')
fill_colors <- c("NWMH" = "#EED477", "NWMO" = "#F58383")
line_colors <- c("NWMH" = "#D6B230", "NWMO" = "#D9534F")

p_overlap <- ggplot(plot_data, aes(x = Score, fill = category)) +
  geom_density(aes(color = category), alpha = 0.55, linewidth = 0.7) +
  geom_vline(data = mean_data, aes(xintercept = grp_mean, color = category), 
             linetype = "dashed", linewidth = 0.8) +
  scale_fill_manual(values = fill_colors) +
  scale_color_manual(values = line_colors) +
  facet_wrap(~ Clock, scales = "free_y", ncol = 4) +
  labs(
    title = "NWMO vs NWMH",
    subtitle = "",
    x = "Standardized Score (INT)", 
    y = "Density"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b = 8)),
    plot.subtitle = element_text(color = "grey40", size = 12, hjust = 0.5, margin = margin(b = 15)),
    strip.background = element_rect(fill = "white", color = "black", linewidth = 1.2),
    strip.text = element_text(face = "bold", size = 13, color = "black"),
    panel.border = element_rect(color = "black", linewidth = 1.2),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(), 
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(color = "black", size = 11),
    axis.title = element_text(face = "bold", margin = margin(t = 12)),
    plot.margin = margin(t = 20, r = 20, b = 15, l = 20)
  )

print(p_overlap)
ggsave(analysis_output("mdas/NWMH-NWMO_score_overlap.pdf"), p_overlap, width = 8, height = 4)
#MHO-MUO----
plot_data <- analysis_data %>%
  filter(category %in% c("MHO", "MUO")) %>% 
  select(category, MDAS_v2_INT, PhenoAge_INT, PAC_INT, MetaboAge_INT) %>%
  pivot_longer(cols = -category, names_to = "Clock", values_to = "Score") %>%
  mutate(
    Clock = case_when(
      Clock == "MDAS_v2_INT" ~ "MDAS v2",
      Clock == "PhenoAge_INT" ~ "PhenoAge",
      Clock == "PAC_INT" ~ "PAC",
      Clock == "MetaboAge_INT" ~ "MetaboAgeMort"
    ),
    Clock = factor(Clock, levels = c("MDAS v2", "PhenoAge", "PAC", "MetaboAgeMort"))
  )

mean_data <- plot_data %>%
  group_by(Clock, category) %>%
  summarise(grp_mean = mean(Score, na.rm = TRUE), .groups = 'drop')

fill_colors <- c("MHO" = "#A0C4C1", "MUO" = "#9AB7D288")
line_colors <- c("MHO" = "#7AA19E", "MUO" = "#0095FF")

p_overlap <- ggplot(plot_data, aes(x = Score, fill = category)) +
  geom_density(aes(color = category), alpha = 0.65, linewidth = 0.7) +
  geom_vline(data = mean_data, aes(xintercept = grp_mean, color = category), 
             linetype = "dashed", linewidth = 0.8) +
  scale_fill_manual(values = fill_colors) +
  scale_color_manual(values = line_colors) +
  facet_wrap(~ Clock, scales = "free_y", ncol = 4) +
  labs(
    title = "MHO vs MUO",
    subtitle = "", 
    x = "Standardized Score (INT)", 
    y = "Density"
  ) +
  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b = 8)),
    plot.subtitle = element_text(color = "grey40", size = 12, hjust = 0.5, margin = margin(b = 15)),
    strip.background = element_rect(fill = "white", color = "black", linewidth = 1.2),
    strip.text = element_text(face = "bold", size = 13, color = "black"),
    panel.border = element_rect(color = "black", linewidth = 1.2),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(), 
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(color = "black", size = 11),
    axis.title = element_text(face = "bold", margin = margin(t = 12)),
    plot.margin = margin(t = 20, r = 20, b = 15, l = 20)
  )

print(p_overlap)
ggsave(analysis_output("mdas/MHO-MUO_score_overlap.pdf"), p_overlap, width = 8, height = 4)
