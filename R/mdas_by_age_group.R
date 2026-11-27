imputed_data <- imputed_data %>%
  mutate(age_group = case_when(
    Age >= 18 & Age <= 44 ~ "Young",
    Age >= 45 & Age <= 59 ~ "Middle Age",
    Age >= 60 & Age <= 74 ~ "Young Old",
    Age >= 75 & Age <= 89 ~ "Old",
    Age >= 90 ~ "Longevity",
    TRUE ~ NA_character_
  )) %>%
  filter(!is.na(age_group))  

age_levels <- c("Young", "Middle Age", "Young Old", "Old", "Longevity")
imputed_data$age_group <- factor(imputed_data$age_group, levels = age_levels)
table(imputed_data$age_group)

age_stats <- imputed_data %>%
  group_by(age_group) %>%
  summarise(
    n = n(),
    mean_score = mean(MDAS_v2_INT, na.rm = TRUE),
    sd_score = sd(MDAS_v2_INT, na.rm = TRUE),
    median_score = median(MDAS_v2_INT, na.rm = TRUE),
    q25 = quantile(MDAS_v2_INT, 0.25, na.rm = TRUE),
    q75 = quantile(MDAS_v2_INT, 0.75, na.rm = TRUE),
    min_score = min(MDAS_v2_INT, na.rm = TRUE),
    max_score = max(MDAS_v2_INT, na.rm = TRUE)
  ) %>%
  arrange(age_group)
print(age_stats)

plot_data <- imputed_data %>%
    filter(!is.na(age_group), !is.na(MDAS_v2_INT)) %>%
    mutate(age_group = factor(age_group, levels = c("Young", "Middle Age", "Young Old")))

JACE_COLOR <- brewer.pal(n = 9, name = "Reds")[c(3, 5, 7)] 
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
        y_position = max(MDAS_v2_INT, na.rm = TRUE) + 0.5, 
        .groups = 'drop'
    )

letter_data <- letter_data %>%
    left_join(summary_stats, by = "age_group")

p <- ggplot(data = plot_data, aes(x = age_group, y = MDAS_v2_INT, fill = age_group)) +
    geom_half_violin(side = "r", alpha = 0.6, color = NA, trim = TRUE, scale = "width", 
                     width = 0.6, position = position_nudge(x = 0.02)) +
    geom_half_boxplot(side = "l", width = 0.15, outlier.shape = NA, alpha = 0.95, 
                      color = "black", linewidth = 0.6,
                      position = position_nudge(x = -0.02)) +
    geom_text(data = letter_data,
              aes(x = age_group, y = y_position, label = letter),
              size = 5.5, fontface = "bold", color = "black", inherit.aes = FALSE) +
    scale_fill_manual(values = JACE_COLOR) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    labs(
        y = "MDAS v2 (INT)", 
        x = "Age Group", 
        title = "Distribution of Aging Scores by Age Group",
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
        axis.title.x = element_text(face = "bold", size = 13, margin = margin(t=10)),
        axis.text.x = element_text(face = "bold", size = 12, color = "black"),
        axis.text.y = element_text(size = 11, color = "black"),
        legend.position = "none"
    )

print(p)
ggsave(analysis_output("mdas/MDAS_v2_agegroup.pdf"), p, width = 8, height = 8)
