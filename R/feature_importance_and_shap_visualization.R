var_imp <- xgb.importance(feature_names = all_features, model = final_model)
top_n <- 30
top_features <- var_imp[1:top_n, ]
current_color <- "#1E90FF"
model_name <- "XGBoost Model"
feature_set_name <- "Selected Features"
test_accuracy <- test_cm$overall["Accuracy"]

p1 <- ggplot(top_features, aes(x = reorder(Feature, Gain), y = Gain)) +
  geom_bar(stat = "identity", fill = current_color, alpha = 0.8, width = 0.7) +
  coord_flip() +
  theme_minimal(base_size = 12) +
  labs(
    title = paste(model_name, "- Top", top_n, "Features"),
    subtitle = paste(feature_set_name, "| Accuracy:", round(test_accuracy, 4)),
    x = "Features",
    y = "Feature Importance Score"
  ) +
  theme(
   axis.text.y = element_text(size = 8),
      plot.title = element_text(size = 14, face = "bold", color = current_color),
      plot.subtitle = element_text(size = 10),
      panel.grid.major.y = element_blank(),
      panel.grid.minor.y = element_blank()
    ) +
    geom_text(aes(label = sprintf("%.3f", Gain)), 
              hjust = -0.1, size = 3, color = "darkblue")
  
   print(p1)

top_features_cum <- top_features %>%
  arrange(desc(Gain)) %>%
  mutate(
    Feature = factor(Feature, levels = Feature),
    Cumulative = cumsum(Gain),
    Percent = Cumulative / sum(var_imp$Gain) * 100,
    Rank = 1:top_n
  )

p2 <- ggplot(top_features_cum, aes(x = Rank, y = Percent)) +
  geom_line(color = current_color, size = 1.2, linetype = "solid") +
  geom_point(color = current_color, size = 3, shape = 19) +
  geom_area(fill = current_color, alpha = 0.15) +
  geom_hline(yintercept = 80, linetype = "dashed", color = "red", alpha = 0.6) +
  geom_text(aes(x = 5, y = 85, label = "80% Threshold"), 
            color = "red", size = 3.5, vjust = -0.5) +
  theme_minimal(base_size = 12) +
  labs(
    title = "Cumulative Feature Importance",
    subtitle = paste("Top", top_n, "features account for", 
                    round(max(top_features_cum$Percent), 1), 
                    "% of total importance"),
    x = "Feature Rank",
    y = "Cumulative Importance (%)"
  ) +
  theme(
    plot.title = element_text(size = 16, face = "bold", color = current_color, hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank()
  ) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, by = 20)) +
  scale_x_continuous(breaks = seq(0, top_n, by = 5)) +
  annotate("text", x = top_n-5, y = max(top_features_cum$Percent)-5, 
           label = paste("Total:", round(sum(top_features$Gain), 2)),
           color = "darkblue", size = 4)

print(p2)
cat("Cumulative feature importance plotted\n\n")
