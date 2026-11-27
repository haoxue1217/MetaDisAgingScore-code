test_eids <- test_data$eid
clock_scores <- cox_analysis %>%
  filter(eid %in% test_eids) %>%
  select(eid, category, 
         PhenoAge_INT, PAC_INT, MetaboAge_INT, MDAS_v2_INT)
clock_scores <- clock_scores %>%
  left_join(test_data %>% select(eid, category) %>% rename(category_test = category), by = "eid")

analysis_data <- cox_analysis %>%
  filter(!is.na(category)) %>%
  mutate(
    unhealthy = ifelse(category %in% c("MUO", "NWMO"), 1, 0),
    obese_unhealthy = ifelse(category == "MUO", 1, 
                             ifelse(category == "MHO", 0, NA)),
    lean_unhealthy = ifelse(category == "NWMO", 1, 
                            ifelse(category == "NWMH", 0, NA))
  )

clocks <- c("MDAS_v2_INT", "PhenoAge_INT", "PAC_INT", "MetaboAge_INT")
clock_names <- c("MDAS", "PhenoAge", "PAC", "MetaboAgeMort")
clock_colors <- c("MDAS" = "#E64B35", "PhenoAge" = "#4DBBD5", 
                  "PAC" = "#F1B656", "MetaboAgeMort" = "#3C5488")

tasks <- list(
  list(name = "Metabolically Healthy vs Unhealthy", 
       outcome = "unhealthy", data = analysis_data),
  list(name = "MHO vs MUO", 
       outcome = "obese_unhealthy", 
       data = analysis_data %>% filter(!is.na(obese_unhealthy))),
  list(name = "NWMH vs NWMO", 
       outcome = "lean_unhealthy", 
       data = analysis_data %>% filter(!is.na(lean_unhealthy)))
)

all_roc_data <- data.frame()
auc_summary <- data.frame() 

for(task in tasks) {
  for(i in 1:length(clocks)) {
    roc_obj <- roc(task$data[[task$outcome]], task$data[[clocks[i]]], quiet = TRUE)
    auc_val <- as.numeric(auc(roc_obj))

    all_roc_data <- rbind(all_roc_data, data.frame(
      Sensitivity = roc_obj$sensitivities,
      Specificity = roc_obj$specificities,
      Clock = clock_names[i],
      Task = task$name
    ))
    auc_summary <- rbind(auc_summary, data.frame(
      Task = task$name,
      Clock = clock_names[i],
      AUC = auc_val
    ))
  }
}

task_levels <- c("Metabolically Healthy vs Unhealthy", "MHO vs MUO", "NWMH vs NWMO")
all_roc_data$Task <- factor(all_roc_data$Task, levels = task_levels)
auc_summary$Task <- factor(auc_summary$Task, levels = task_levels)

all_roc_data$Clock <- factor(all_roc_data$Clock, levels = clock_names)
auc_summary$Clock <- factor(auc_summary$Clock, levels = clock_names)

auc_summary <- auc_summary %>%
  group_by(Task) %>%
  mutate(
    label = paste0(Clock, " AUC: ", sprintf("%.3f", AUC)),
    x_pos = 0.40, 
    y_pos = seq(0.35, 0.05, length.out = n()) 
  ) %>%
  ungroup()

p <- ggplot(all_roc_data, aes(x = 1 - Specificity, y = Sensitivity, color = Clock)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey60", linewidth = 0.6) +
  geom_line(linewidth = 1) +
  geom_text(data = auc_summary, 
            aes(x = x_pos, y = y_pos, label = label, color = Clock),
            hjust = 0, size = 3.8, fontface = "bold", show.legend = FALSE) +
  
  scale_color_manual(values = clock_colors) +
  facet_wrap(~ Task, ncol = 3) +
  coord_fixed() + 

  labs(title = "Discriminative Performance Across Metabolic Phenotypes",
       subtitle = "",
       x = "1 - Specificity (False Positive Rate)",
       y = "Sensitivity (True Positive Rate)",
       color = "Aging Clocks") +

  theme_bw(base_size = 14) +
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 12),
    strip.background = element_rect(fill = "white", color = "black", linewidth = 1),
    strip.text = element_text(face = "bold", size = 12, color = "black"),

    panel.border = element_rect(color = "black", linewidth = 1),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "grey90", linetype = "solid"),
    axis.text = element_text(color = "black", size = 11),
    axis.title = element_text(face = "bold", margin = margin(t = 10, r = 10)),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16, margin = margin(b = 8)),
    plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 12, margin = margin(b = 15)),

    plot.margin = margin(t = 20, r = 20, b = 15, l = 20)
  )

print(p)
ggsave(analysis_output("mdas/auc_comparison.pdf"), 
       p, width = 12, height = 6)

reference_clock <- "MDAS_v2_INT"
ref_name <- "MDAS v2"
comparator_clocks <- c("PhenoAge_INT", "PAC_INT", "MetaboAge_INT")
comp_names <- c("PhenoAge", "PAC", "MetaboAgeMort")
delong_results_list <- list()

for(task in tasks) {
  
  data_sub <- task$data
  outcome_col <- task$outcome
  
  roc_ref <- roc(data_sub[[outcome_col]], data_sub[[reference_clock]], quiet = TRUE)
  ci_ref <- ci.auc(roc_ref) 
  for(i in seq_along(comparator_clocks)) {
    comp_col <- comparator_clocks[i]
    comp_name <- comp_names[i]

    roc_comp <- roc(data_sub[[outcome_col]], data_sub[[comp_col]], quiet = TRUE)
    ci_comp <- ci.auc(roc_comp)
    delong_test <- roc.test(roc_ref, roc_comp, method = "delong")

    res_row <- data.frame(
      Task = task$name,
      Reference = ref_name,
      Ref_AUC_CI = sprintf("%.3f (%.3f-%.3f)", ci_ref[2], ci_ref[1], ci_ref[3]),
      Comparator = comp_name,
      Comp_AUC_CI = sprintf("%.3f (%.3f-%.3f)", ci_comp[2], ci_comp[1], ci_comp[3]),
      Delta_AUC = sprintf("%+.3f", ci_ref[2] - ci_comp[2]),
      Z_Statistic = sprintf("%.3f", delong_test$statistic),
      P_Value = delong_test$p.value
    )
    delong_results_list[[length(delong_results_list) + 1]] <- res_row
  }
}

delong_df <- do.call(rbind, delong_results_list)
delong_df <- delong_df %>%
  mutate(
    P_Value_Fmt = ifelse(P_Value < 0.001, "<0.001", sprintf("%.3f", P_Value))
  ) %>%
  select(-P_Value) %>%
  rename(`P Value` = P_Value_Fmt)

delong_table <- delong_df %>%
  gt(rowname_col = "Comparator", groupname_col = "Task") %>%
  tab_header(
    title = md("**DeLong's Test for ROC Curves Comparison**"),
    subtitle = md("")
  ) %>%
  cols_label(
    Reference = "Reference Clock",
    Ref_AUC_CI = "Reference AUC (95% CI)",
    Comparator = "Comparator Clock",
    Comp_AUC_CI = "Comparator AUC (95% CI)",
    Delta_AUC = "Δ AUC",
    Z_Statistic = "Z-Statistic"
  ) %>%
  cols_align(
    align = "center",
    columns = c(Ref_AUC_CI, Comp_AUC_CI, Delta_AUC, Z_Statistic, `P Value`)
  ) %>%
  tab_style(
    style = list(
      cell_text(weight = "bold", color = "#D32F2F")
    ),
    locations = cells_body(
      columns = `P Value`,
      rows = `P Value` == "<0.001" | as.numeric(`P Value`) < 0.05
    )
  ) %>%
  tab_options(
    table.border.top.color = "black",
    table.border.top.width = px(2),
    table.border.bottom.color = "black",
    table.border.bottom.width = px(2),
    heading.border.bottom.color = "black",
    heading.border.bottom.width = px(1),
    column_labels.border.top.color = "black",
    column_labels.border.top.width = px(1),
    column_labels.border.bottom.color = "black",
    column_labels.border.bottom.width = px(1),
    row_group.border.top.color = "black",
    row_group.border.bottom.color = "black",
    row_group.font.weight = "bold"
  )

delong_table
gtsave(delong_table, analysis_output("mdas/DeLong_Test_Results.docx"))
