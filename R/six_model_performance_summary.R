model_names <- c("SVM", "Naive Bayes", "KNN", "LDA", "Decision Tree", "Random Forest", "XGBoost")
results_list <- list(svm_result, nb_result, knn_result, lda_result, tree_result, rf_final_result, xgboost_result)

comparison_df <- data.frame(
  Model = model_names,
  Accuracy = sapply(results_list, function(x) x$metrics$test$accuracy),
  Kappa = sapply(results_list, function(x) x$metrics$test$kappa)
) %>% arrange(desc(Accuracy))

print(comparison_df)

comparison_df_no_svm <- comparison_df %>% 
  filter(Model != "SVM") %>%
  arrange(desc(Accuracy))

low_saturation_colors <- c(
  "XGBoost" = "#B0E0E6",
  "Random Forest" = "#FFB6C1",
  "LDA" = "#FFE2CE",
  "Naive Bayes" = "#DDA0DD",
  "Decision Tree" = "#C4D8E9",
  "KNN" = "#E2F0CB"
)

ggplot(comparison_df_no_svm, aes(x = reorder(Model, -Accuracy), y = Accuracy)) +

  geom_bar(aes(fill = Model), stat = "identity", width = 0.6, alpha = 0.8, show.legend = FALSE) +

  geom_line(aes(group = 1, x = as.numeric(reorder(Model, -Accuracy))), 
            color = "gray70", size = 0.8, linetype = "dashed", alpha = 0.6) +

  geom_point(aes(x = reorder(Model, -Accuracy), color = Model), 
             size = 4, fill = "white", shape = 21, stroke = 1.5, show.legend = FALSE) +

  geom_text(aes(label = sprintf("%.3f", Accuracy)), 
            vjust = -2, fontface = "bold", size = 4, color = "gray20") +

  scale_fill_manual(values = low_saturation_colors) +
  scale_color_manual(values = low_saturation_colors) +

  coord_cartesian(ylim = c(0, 0.85)) + 
  scale_y_continuous(breaks = seq(0, 0.8, 0.2), 
                     labels = scales::percent_format(accuracy = 1)) +

  labs(title = "Machine Learning Performance Comparison",
       subtitle = "",
       x = NULL,
       y = "Test Set Accuracy") +

  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 18, hjust = 0.5, color = "#2F4F4F"),
    plot.subtitle = element_text(size = 11, hjust = 0.5, color = "gray50", margin = margin(b=25)),

    axis.text.x = element_text(face = "bold", size = 11, color = "black"),
    axis.text.y = element_text(size = 10, color = "gray40"),

    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(color = "gray95", linetype = "solid"),
    panel.grid.minor.y = element_blank(),

    panel.background = element_blank(),
    plot.margin = margin(30, 30, 30, 30)
  )

name_map <- c(
  "MHO" = "MHO", "MUO" = "MUO", "NWMH" = "NWMH", "NWMO" = "NWMO",
  "0" = "MHO", "1" = "MUO", "2" = "NWMH", "3" = "NWMO",
  "Healthy" = "MHO", "Borderline" = "MUO", "Prediabetic" = "NWMH", "Diabetic" = "NWMO"
)

extract_sens_unified <- function(result, model_name) {
  sens_data <- result$metrics$test$by_class

  sens_vec <- sens_data[, "Sensitivity"]
  original_names <- names(sens_vec)
  cleaned_names <- gsub("Class: ", "", original_names)
  cleaned_names <- trimws(cleaned_names)

  mapped_names <- ifelse(cleaned_names %in% names(name_map), 
                         name_map[cleaned_names], 
                         NA)
  
  df <- data.frame(
    Model = model_name, 
    Class = mapped_names, 
    Sensitivity = as.numeric(sens_vec),
    stringsAsFactors = FALSE
  )
  
  df <- df %>% filter(Class %in% c("NWMH", "MHO", "MUO", "NWMO"))
  
  return(df)
}

class_perf_combined <- bind_rows(
  lapply(1:length(results_list_final), function(i) {
    extract_sens_unified(results_list_final[[i]], model_names_final[i])
  })
)

class_perf_combined$Class <- factor(class_perf_combined$Class, 
                                    levels = c("NWMH", "MHO", "MUO", "NWMO"))
p1 <- ggplot(class_perf_combined, aes(x = Model, y = Class, fill = Sensitivity)) +
  geom_tile(color = "white", size = 1) +
  scale_fill_gradient(low = "#F7FBFF", high = "#FCB", limits = c(0, 1)) + 
  geom_text(aes(label = sprintf("%.2f", Sensitivity)), 
            color = "#4A4A4A", fontface = "bold", size = 4) +
  labs(title = "A. Class-specific Sensitivity Heatmap",
       x = NULL, y = "Metabolic Phenotype", fill = "Sens") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", color = "gray30"),
    axis.text.y = element_text(face = "bold", color = "gray30"),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", size = 15)
  )

p2 <- ggplot(class_perf_combined, aes(x = Class, y = Sensitivity, group = Model, color = Model)) +

  annotate("rect", xmin = 0.5, xmax = 2.5, ymin = 0, ymax = 1, fill = "#E8F5E9", alpha = 0.3) +
  annotate("rect", xmin = 2.5, xmax = 4.5, ymin = 0, ymax = 1, fill = "#FFEBEE", alpha = 0.3) +

  geom_line(size = 1.2, alpha = 0.8) +
  geom_point(size = 3, fill = "white", shape = 21, stroke = 1.5) +

  geom_vline(xintercept = 2.5, linetype = "dashed", color = "gray40") +
  scale_color_manual(values = low_saturation_colors) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  
  labs(title = "B. Model Interaction Trends",
       subtitle = "Healthy (Left) vs Unhealthy (Right)",
       x = "Metabolic Progression", y = "Sensitivity") +
  theme_minimal() +
  theme(legend.position = "right",
        axis.text.x = element_text(face = "bold"),
        plot.title = element_text(face = "bold"))

final_combined_plot <- (p1 | p2) + 
  plot_layout(widths = c(1, 1.2)) +
  plot_annotation(
    title = 'Comprehensive Evaluation of Metabolic State Recognition',
    subtitle = '',
    theme = theme(plot.title = element_text(size = 20, face = "bold", hjust = 0.5))
  )

print(final_combined_plot)
