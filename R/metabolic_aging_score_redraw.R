x_min <- min(merge$metabolic_aging_score)
x_max <- max(merge$metabolic_aging_score)
x_breaks <- seq(floor(x_min/5)*5, ceiling(x_max/5)*5, by = 5) 

ggplot(merge, aes(x = metabolic_aging_score, fill = category)) +
  annotate(
    "rect",
    xmin = -Inf, xmax = Inf,
    ymin = -Inf, ymax = Inf,
    fill = "white", color = NA, alpha = 0.5
  ) +
  
  geom_histogram(aes(y = ..density..), bins = 30, 
                 color = "black", alpha = 0.7, show.legend = FALSE) +

  geom_density(color = "black", linewidth = 0.8, alpha = 0.2) +

  geom_vline(data = aggregate(metabolic_aging_score ~ category, merge, median),
             aes(xintercept = metabolic_aging_score),
             color = "red", linetype = "dashed", linewidth = 0.6) +

  facet_wrap(
    ~category,
    ncol = 1,
    scales = "free_y"  
  ) +
  scale_x_continuous(
    limits = c(x_min, x_max),
    breaks = x_breaks,
    expand = c(0, 0)
  ) + 
  
  scale_fill_manual(values = group_colors) +
  labs(title = "Metabolic Aging Score Distribution by Category",
       subtitle = "",
       x = "Metabolic Aging Score", 
       y = "") +

  theme_ipsum(base_size = 14) +
  theme(
    axis.line.x = element_line(color = "black", linewidth = 0.6),
    axis.line.y = element_line(color = "black", linewidth = 0.6),
    strip.text = element_text(face = "bold", size = 12, color = "black",hjust = 0.5),
    strip.background = element_rect(fill = "#EEEEEE", color = NA),
    panel.spacing = unit(1, "lines"),
    plot.title = element_text(hjust = 0.3),
    plot.subtitle = element_text(hjust = 0.5)
  )

plot_data <- merge %>%
  filter(!is.na(category), !is.na(metabolic_aging_score)) %>%
  mutate(category = factor(category, levels = c("MHO", "NWMH", "NWMO", "MUO")))

JACE_COLOR <- brewer.pal(n = length(unique(plot_data$category)), name = "Set1")

anova_result <- aov(metabolic_aging_score ~ category, data = plot_data)
summary(anova_result)
tukey_result <- TukeyHSD(anova_result)
tukey_pvalues <- tukey_result$category[, "p adj"]

groups <- rownames(tukey_result$category)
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
  category = names(multcomp_letters$Letters),
  letter = multcomp_letters$Letters
)

summary_stats <- plot_data %>%
  group_by(category) %>%
  summarise(
    y_position = max(metabolic_aging_score, na.rm = TRUE) * 1.08,
    .groups = 'drop'
  )

letter_data <- letter_data %>%
  left_join(summary_stats, by = "category")

p <- ggplot(data = plot_data, aes(x = category, y = metabolic_aging_score, fill = category)) +

  geom_flat_violin(position = position_nudge(x = 0.2, y = 0), alpha = 0.6, color = NA) + 

  geom_point(aes(color = category), 
             position = position_jitter(width = 0.15), 
             size = 1, alpha = 0.4) + 

  geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.8, color = "black") +

  geom_text(data = letter_data,
            aes(x = category, y = y_position, label = letter),
            size = 5, fontface = "bold", vjust = -0.5) +

  labs(y = "Metabolic Aging Score", x = "Metabolic Category", 
       title = "Distribution of Aging Scores by Category",
       subtitle = "Different letters indicate significant differences (p < 0.001, Tukey HSD test)") +

  scale_fill_manual(values = group_colors) +
  scale_colour_manual(values = group_colors) + 
  scale_y_continuous(
    limits = c(
      min(plot_data$metabolic_aging_score) * 0.8, 
      max(letter_data$y_position) * 1.1
    ),
    expand = expansion(mult = c(0.05, 0.15))
  ) +

  theme_minimal() +
  theme(
    text = element_text(family = "serif", size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray40"),
    axis.title = element_text(face = "bold"),
    legend.position = "none"
  )

print(p)

plot_data <- imputed_data %>%
  filter(!is.na(age_group), !is.na(metabolic_aging_score)) %>%
  mutate(age_group = factor(age_group, levels = c("Young", "Middle Age", "Young-Old")))
plot_data <- plot_data %>%
  mutate(
    age_group = recode(age_group,
      "Young-Old" = "Young Old"
    ) %>%
    factor(levels = c("Young", "Middle Age", "Young Old"))
  )

JACE_COLOR <- brewer.pal(n = 9, name = "Reds")[c(3, 5, 7)] 

anova_result <- aov(metabolic_aging_score ~ age_group, data = plot_data)
summary(anova_result)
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
    y_position = max(metabolic_aging_score, na.rm = TRUE) * 1.08,
    .groups = 'drop'
  )

letter_data <- letter_data %>%
  left_join(summary_stats, by = "age_group")

p <- ggplot(data = plot_data, aes(x = age_group, y = metabolic_aging_score, fill = age_group)) +

  geom_flat_violin(position = position_nudge(x = 0.2, y = 0), alpha = 0.6, color = NA) + 

  geom_point(aes(color = age_group), 
             position = position_jitter(width = 0.15), 
             size = 1, alpha = 0.4) + 

  geom_boxplot(width = 0.1, outlier.shape = NA, alpha = 0.8, color = "black") +

  geom_text(data = letter_data,
            aes(x = age_group, y = y_position, label = letter),
            size = 5, fontface = "bold", vjust = -0.5) +

  labs(y = "Metabolic Aging Score", x = "Age_Group", 
       title = "Distribution of Aging Scores by Age Group",
       subtitle = "Different letters indicate significant differences (p < 0.001, Tukey HSD test)") +

  scale_fill_manual(values = JACE_COLOR) +
  scale_colour_manual(values = JACE_COLOR) + 
  scale_y_continuous(
    limits = c(
      min(plot_data$metabolic_aging_score) * 0.8, 
      max(letter_data$y_position) * 1.1
    ),
    expand = expansion(mult = c(0.05, 0.15))
  ) +

  theme_minimal() +
  theme(
    text = element_text(family = "serif", size = 12),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray40"),
    axis.title = element_text(face = "bold"),
    legend.position = "none"
  )
