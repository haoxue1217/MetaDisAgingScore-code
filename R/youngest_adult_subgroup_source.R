young_icd_data <- cox_icd %>%
  filter(Age < 45) %>%
  mutate(
    internal_z_score = as.numeric(scale(MDAS_v2_INT)),
    risk_level = case_when(
      internal_z_score > 1 ~ "High",
      internal_z_score < -1 ~ "Low",
      TRUE ~ "Medium"
    ),
    risk_level = factor(risk_level, levels = c("Low", "Medium", "High"))
  )
print(table(young_icd_data$risk_level))

disease_info <- list(
  "Heart Failure"          = list(status = "status_Heart_failure",         date = "Heart_failure_date"),
  "Myocardial Infarction"  = list(status = "status_Myocardial_Infarction", date = "Myocardial_Infarction_date"),
  "Hypertension"           = list(status = "status_Hypertension",          date = "Hypertension_date"),
  "Type 2 Diabetes"        = list(status = "status_T2D",                   date = "T2D_date"),
  "Stroke"                 = list(status = "status_Stroke",                date = "Stroke_date"),
  "COPD"                   = list(status = "status_COPD",                  date = "COPD_date"),
  "Dementia"               = list(status = "status_Dementia",              date = "Dementia_date"),
  "Cancer"                 = list(status = "status_Cancer",                date = "Cancer_date"),
  "Chronic Kidney Disease" = list(status = "status_CKD",                   date = "CKD_date")
)

inc_list <- list()
for(d_name in names(disease_info)) {
  s_col <- disease_info[[d_name]]$status
  date_col <- disease_info[[d_name]]$date
  
  if(s_col %in% colnames(young_icd_data) && date_col %in% colnames(young_icd_data)) {
    group_data <- young_icd_data %>%
      filter(is.na(.data[[date_col]]) | as.Date(.data[[date_col]]) > as.Date(assessment_date)) %>%
      group_by(risk_level) %>%
      summarise(Incidence = mean(.data[[s_col]], na.rm = TRUE) * 100, .groups = "drop") %>%
      mutate(Outcome = d_name)
    
    inc_list[[d_name]] <- group_data
  } else {
  }
}

inc_df <- bind_rows(inc_list)
inc_wide <- inc_df %>%
  pivot_wider(names_from = risk_level, values_from = Incidence) %>%
  mutate(
    Fold_M_L = ifelse(Low > 0, Medium / Low, NA),
    Fold_H_M = ifelse(Medium > 0, High / Medium, NA),
    Fold_H_L = ifelse(Low > 0, High / Low, NA),
    Outcome = reorder(Outcome, High)
  )

inc_long <- inc_df %>% mutate(Outcome = factor(Outcome, levels = levels(inc_wide$Outcome)))

col_low <- "#7EB4CB"
col_med <- "#F3BA8E"
col_high <- "#DA4B41"

p_dumbbell_young <- ggplot(inc_wide, aes(y = Outcome)) +
  geom_segment(aes(x = Low, xend = High, y = Outcome, yend = Outcome), 
               color = "grey85", linewidth = 2.5) +

  geom_curve(aes(x = Low, y = Outcome, xend = Medium, yend = Outcome),
             curvature = -0.35, linetype = "longdash", color = col_low, linewidth = 0.8) +
  geom_text(aes(x = (Low + Medium)/2, y = as.numeric(Outcome) + 0.35, 
                label = ifelse(is.na(Fold_M_L), "", sprintf("%.1f", Fold_M_L))), 
            color = col_low, fontface = "italic", size = 3.5) +

  geom_curve(aes(x = Medium, y = Outcome, xend = High, yend = Outcome),
             curvature = -0.35, linetype = "longdash", color = col_med, linewidth = 0.8) +
  geom_text(aes(x = (Medium + High)/2, y = as.numeric(Outcome) + 0.35, 
                label = ifelse(is.na(Fold_H_M), "", sprintf("%.1f", Fold_H_M))), 
            color = col_med, fontface = "italic", size = 3.5) +
            
  geom_curve(aes(x = Low, y = Outcome, xend = High, yend = Outcome),
             curvature = 0.35, linetype = "dotted", color = col_high, linewidth = 1) +
  geom_text(aes(x = (Low + High)/2, y = as.numeric(Outcome) - 0.35, 
                label = ifelse(is.na(Fold_H_L), "", sprintf("%.1f", Fold_H_L))), 
            color = col_high, fontface = "italic", size = 3.5) +
  geom_point(data = inc_long, aes(x = Incidence, y = Outcome, color = risk_level), size = 6) +
  scale_color_manual(values = c("Low" = col_low, "Medium" = col_med, "High" = col_high), 
                     name = "MDAS Risk") +
  geom_text(aes(x = High + max(inc_wide$High, na.rm=TRUE)*0.03, label = sprintf("%.1f%%", High)), 
            hjust = 0, fontface = "bold", size = 4.5, color = "black") +
            
  scale_x_continuous(limits = c(0, max(inc_wide$High, na.rm = TRUE) * 1.15)) +
  labs(
    title = "Incident Disease Probability in Young Individuals (<45y)",
    subtitle = "Numbers on arcs represent Relative Risk (Fold Change)",
    x = "Cumulative Incidence (%)",
    y = NULL
  ) +
  theme_minimal(base_size = 15) +
  coord_cartesian(clip = "off") +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color = "grey90", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(face = "bold", size = 13, color = "black"),
    axis.text.x = element_text(size = 12, color = "black"),
    axis.title.x = element_text(face = "bold", margin = margin(t = 15)),
    legend.position = "top",
    legend.title = element_text(face = "bold", size = 14, margin = margin(r = 15)),
    legend.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5, margin = margin(b=8)),
    plot.subtitle = element_text(color = "grey40", size = 11, hjust = 0.5, margin = margin(b=15)),
    plot.margin = margin(t = 20, r = 40, b = 20, l = 10)
  )

print(p_dumbbell_young)
ggsave(analysis_output("mdas/Young_Group_Dumbbell_Incidence.pdf"), p_dumbbell_young, width = 10, height = 8)

inc_heatmap <- inc_df %>%
  group_by(Outcome) %>%
  mutate(
    Scaled_Inc = (Incidence - min(Incidence)) / (max(Incidence) - min(Incidence) + 1e-6)
  ) %>%
  ungroup()

high_order <- inc_heatmap %>% filter(risk_level == "High") %>% arrange(Incidence) %>% pull(Outcome)
inc_heatmap$Outcome <- factor(inc_heatmap$Outcome, levels = high_order)

p_heatmap <- ggplot(inc_heatmap, aes(x = risk_level, y = Outcome, fill = Scaled_Inc)) +
  geom_tile(color = "white", linewidth = 1.5) +
  geom_text(aes(label = sprintf("%.1f%%", Incidence), 
                color = Scaled_Inc > 0.6), 
            size = 5.5, fontface = "bold", family = "serif") +
  scale_color_manual(values = c("TRUE" = "white", "FALSE" = "black"), guide = "none") +
  scale_fill_gradientn(colors = c("#F4F8FB", "#F1B656", "#E64B35"), guide = "none") +
  scale_x_discrete(position = "top") + 
  
  labs(
    title = "Risk Heatmap: Incident Disease in Young Cohort (<45y)",
    subtitle = "",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 15) +
  theme(
    text = element_text(family = "serif"),
    plot.title = element_text(face = "bold", size = 17, hjust = 0.5, margin = margin(b = 8)),
    plot.subtitle = element_text(color = "grey40", size = 11, hjust = 0.5, margin = margin(b = 20)),
    axis.text.y = element_text(face = "bold", color = "black", size = 13),
    axis.text.x.top = element_text(face = "bold", color = "black", size = 14, margin = margin(b = 10)),
    panel.grid = element_blank(), 
    plot.margin = margin(t = 20, r = 20, b = 20, l = 10)
  )

print(p_heatmap)
ggsave(analysis_output("mdas/Young_Group_Risk_Heatmap.pdf"), p_heatmap, width = 8, height = 7)
