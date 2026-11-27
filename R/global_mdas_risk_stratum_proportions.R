cox_analysis <- cox_analysis %>%
  mutate(
    risk_level = case_when(
      MDAS_v2_INT > 1 ~ "High",
      MDAS_v2_INT > -1 ~ "Medium",
      TRUE ~ "Low"
    )
  )

table(cox_analysis$category, cox_analysis$risk_level)

risk_tab <- table(cox_analysis$category, cox_analysis$risk_level)

plot_data <- as.data.frame(risk_tab) %>%
  rename(category = Var1, risk_level = Var2, N = Freq) %>%
  mutate(
    category = factor(category, levels = c("NWMH", "MHO", "NWMO", "MUO")),
    risk_level = factor(risk_level, levels = c("High", "Medium", "Low"))
  ) %>%
  group_by(category) %>%
  mutate(
    pct = N / sum(N) * 100
  ) %>%
  ungroup()

risk_colors <- c(
  "High"   = "#DF6B66", 
  "Medium" = "#F4CB68", 
  "Low"    = "#5FA5D2"   
)

text_colors <- c(
  "High"   = "white",
  "Medium" = "black",  
  "Low"    = "white"
)
p <- ggplot(plot_data, aes(x = category, y = pct, fill = risk_level)) +
  geom_col(width = 0.65, color = "white", linewidth = 1.2) +
  geom_text(
    aes(label = ifelse(pct > 5, paste0(sprintf("%.1f", pct), "%"), ""),
        color = risk_level), 
    position = position_stack(vjust = 0.5),
    size = 4.5, fontface = "bold", show.legend = FALSE
  ) +
  geom_text(
    data = plot_data %>% filter(risk_level == "High", pct <= 5),
    aes(x = category, y = 102.5, label = paste0(sprintf("%.1f", pct), "%")),
    size = 4, fontface = "bold", color = "#DF6B66",
    vjust = 0 
  ) +
  geom_text(
    data = plot_data %>% filter(risk_level == "Low", pct <= 5),
    aes(x = category, y = -1.5, label = paste0(sprintf("%.1f", pct), "%")), 
    size = 4, fontface = "bold", color = "#5FA5D2", 
    vjust = 1 
  ) +
  
  scale_fill_manual(values = risk_colors) +
  scale_color_manual(values = text_colors) +
  
  scale_y_continuous(expand = expansion(mult = c(0, 0.1)), limits = c(-5, 108)) +
  
  labs(
    title = "Risk Stratification by Metabolic Phenotype",
    subtitle = "",
    x = NULL,
    y = "Proportion (%)",
    fill = "Risk Level"
  ) +
  theme_classic(base_size = 14) +
  theme(
    panel.grid.major.y = element_line(color = "grey85", linetype = "dashed"),
    axis.line.x = element_blank(), 
    axis.line.y = element_line(color = "black", linewidth = 0.8),
    axis.ticks.x = element_blank(), 
    axis.ticks.y = element_line(color = "black", linewidth = 0.8),
    axis.text.x = element_text(face = "bold", size = 13, color = "black", margin = margin(t = 8)),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.y = element_text(face = "bold", margin = margin(r = 12)),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b = 8)),
    plot.subtitle = element_text(size = 11, color = "grey40", hjust = 0.5, margin = margin(b = 15)),
    legend.position = "top",
    legend.title = element_text(face = "bold", size = 12, margin = margin(r = 10)),
    legend.text = element_text(size = 11)
  ) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.8)

print(p)
ggsave(analysis_output("figures/mdas/mdas_risk_strata.pdf"), p, width = 6, height = 8)
