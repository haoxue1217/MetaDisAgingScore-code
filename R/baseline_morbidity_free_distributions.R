p <- ggplot(data = plot_data, aes(x = category, y = MDAS_v2_INT, fill = category)) +
  geom_violin(alpha = 0.5, color = NA, trim = TRUE, scale = "width", width = 0.8) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.95, 
               color = "black", linewidth = 0.6, fill = "white") +
  geom_text(data = letter_data,
            aes(x = category, y = y_position, label = letter),
            size = 5.5, fontface = "bold", color = "black", inherit.aes = FALSE) +
  scale_fill_manual(values = group_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(
    y = "MDAS v2 (INT)",
    x = NULL, 
    title = "MDAS v2 by Metabolic Phenotype in Baseline-Healthy Individuals",
    subtitle = ""
  ) +
  theme_classic(base_size = 14) +
  theme(
    text = element_text(family = "serif"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.8),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray40"),
    axis.title.y = element_text(face = "bold", size = 13),
    axis.text.x = element_text(face = "bold", size = 12, color = "black"),
    axis.text.y = element_text(size = 11, color = "black"),
    legend.position = "none"
  )

print(p)
ggsave(analysis_output("mdas/MDAS_v2_categories_BaselineHealthy.pdf"), p, width = 8, height = 8)

plot_data <- cox_sub_healthy %>%
  filter(!is.na(age_group), !is.na(MDAS_v2_INT)) %>%
  mutate(age_group = factor(age_group, levels = c("Young", "Middle_Age", "Young_Old")))
plot_data %>%
  group_by(age_group) %>%
  summarise(
    N = n(),
    Mean = round(mean(MDAS_v2_INT, na.rm = TRUE), 3),
    SD = round(sd(MDAS_v2_INT, na.rm = TRUE), 3),
    Median = round(median(MDAS_v2_INT, na.rm = TRUE), 3),
    Q1 = round(quantile(MDAS_v2_INT, 0.25, na.rm = TRUE), 3),
    Q3 = round(quantile(MDAS_v2_INT, 0.75, na.rm = TRUE), 3)
  ) %>%
  print()
anova_result <- aov(MDAS_v2_INT ~ age_group, data = plot_data)
tukey_result <- TukeyHSD(anova_result)
tukey_pvalues <- tukey_result$age_group[, "p adj"]

groups <- rownames(tukey_result$age_group)
group_names <- unique(unlist(strsplit(groups, "-")))

p_matrix <- matrix(1, nrow = length(group_names), ncol = length(group_names),
                   dimnames = list(group_names, group_names))

for(i in 1:length(groups)) {
  pair <- strsplit(groups[i], "-")[[1]]
  p_matrix[pair[1], pair[2]] <- tukey_pvalues[i]
  p_matrix[pair[2], pair[1]] <- tukey_pvalues[i]
}

multcomp_letters <- multcompLetters(p_matrix, compare = "<", threshold = 0.001, Letters = letters)

letter_data <- data.frame(
  age_group = names(multcomp_letters$Letters),
  letter = multcomp_letters$Letters
)

summary_stats <- plot_data %>%
  group_by(age_group) %>%
  summarise(
    y_position = max(MDAS_v2_INT, na.rm = TRUE) + 0.3,
    .groups = 'drop'
  )

letter_data <- letter_data %>%
  left_join(summary_stats, by = "age_group")
age_colors <- brewer.pal(n = 9, name = "Reds")[c(3, 5, 7)]
names(age_colors) <- c("Young", "Middle_Age", "Young_Old")
p <- ggplot(data = plot_data, aes(x = age_group, y = MDAS_v2_INT, fill = age_group)) +
  geom_violin(alpha = 0.5, color = NA, trim = TRUE, scale = "width", width = 0.7) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.95, 
               color = "black", linewidth = 0.6, fill = "white") +
  geom_text(data = letter_data,
            aes(x = age_group, y = y_position, label = letter),
            size = 5.5, fontface = "bold", color = "black", inherit.aes = FALSE) +
  scale_fill_manual(values = age_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(
    y = "MDAS v2 (INT)",
    x = NULL, 
    title = "MDAS v2 by Age Group in Baseline-Healthy Individuals",
    subtitle = ""
  ) +
  theme_classic(base_size = 14) +
  theme(
    text = element_text(family = "serif"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.8),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray40"),
    axis.title.y = element_text(face = "bold", size = 13),
    axis.text.x = element_text(face = "bold", size = 13, color = "black"),
    axis.text.y = element_text(size = 11, color = "black"),
    legend.position = "none"
  )

print(p)
ggsave(analysis_output("mdas/MDAS_v2_BaselineHealthy_AgeGroups.pdf"),p, width = 8, height = 8)
