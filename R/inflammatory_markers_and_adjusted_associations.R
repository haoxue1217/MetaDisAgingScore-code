summary(data$p30710_i0)
CRP_data <- data %>%
    dplyr::select(
      eid,
      Age,
      category,
      Sex = p31,
      ethnicity = ethnicity,   #ethnicity     
      education = education,    #education
      Smoke = Smoke,        #Smoke 
      Alcohol = Alcohol,    #Alcohol
      CRP = p30710_i0
    )
CRP_data <- CRP_data[complete.cases(category), ]
CRP_clean<- CRP_data[complete.cases(CRP), ]
data$NLR <- data$p30140_i0 / data$p30120_i0 
CRP_clean <- merge(CRP_clean,
                  data[, c("eid","NLR","p30000_i0" ,"BMI", "sys_bp","dia_bp","p30750_i0","p30740_i0","p30870_i0","p30760_i0")], 
                  by = "eid", 
                  all.x = TRUE)
colnames(CRP_clean)
colnames(CRP_clean)[c(11,15,16,17,18)]<- c("WBC","HbA1c","FBG","TG","HDL")

inflammatory_vars <- c("CRP", "WBC", "NLR")
group_colors <- c("NWMH" = "#FFF3CA", "MHO" = "#8C9FCA", "NWMO" = "#F58383", "MUO" = "#FB8C62")

cutoff_values <- CRP_clean %>%
  select(all_of(inflammatory_vars)) %>%
  summarise(across(everything(), ~quantile(., 0.99, na.rm = TRUE)))

inflam_long <- CRP_clean %>%
  pivot_longer(cols = all_of(inflammatory_vars), names_to = "Biomarker", values_to = "Value") %>%
  mutate(

    Value_plot = case_when(
      Biomarker == "CRP" ~ pmin(Value, cutoff_values$CRP),
      Biomarker == "WBC" ~ pmin(Value, cutoff_values$WBC),
      Biomarker == "NLR" ~ pmin(Value, cutoff_values$NLR),
      TRUE ~ Value
    ),

    Biomarker = factor(Biomarker, 
                      levels = c("CRP", "WBC", "NLR"),
                      labels = c("CRP (mg/L)", "WBC (×10⁹/L)", "Neutrophil-Lymphocyte Ratio"))
  )

stat_positions <- inflam_long %>%
  group_by(Biomarker) %>%
  summarise(
    y_max = quantile(Value, 0.95, na.rm = TRUE),
    y_step = y_max * 0.08
  )

p_inflam <- ggplot(inflam_long, aes(x = category, y = Value_plot, fill = category)) +

  geom_violin(alpha = 0.6, trim = TRUE, color = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, alpha = 0.8) +

  stat_compare_means(
    comparisons = list(c("NWMH", "MHO"), c("NWMH", "NWMO"), c("NWMH", "MUO"),
                      c("MHO", "NWMO"), c("MHO", "MUO"), c("NWMO", "MUO")),
    method = "wilcox.test",
    label = "p.signif",
    tip.length = 0.01,
    size = 3.5,
    step.increase = 0.08,  
    y.position = function(x) {
      ifelse(x$group1[1] == "NWMH",
             stat_positions$y_max[stat_positions$Biomarker == x$variable] * 1.05,
             stat_positions$y_max[stat_positions$Biomarker == x$variable] * 1.05)
    }
  ) +
  
  facet_wrap(~Biomarker, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = group_colors) +
  labs(
    title = "Inflammatory Markers Across Metabolic Groups",
    x = NULL, 
    y = "Biomarker Level (Truncated at 99th Percentile)"
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11),
    axis.title.y = element_text(size = 12),
    strip.background = element_rect(fill = "gray95", color = NA),
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.spacing = unit(1.5, "lines")
  )

print(p_inflam)

CRP_clean <- CRP_clean %>%
  mutate(
    log_CRP = log(CRP + 0.1),  
    log_WBC = log(WBC + 0.1),
    log_NLR = log(NLR + 0.1), 
    across(starts_with("log_"), ~ifelse(is.infinite(.) | is.na(.), NA, .))
  ) %>%
  drop_na(log_CRP, log_WBC, log_NLR, Age, Sex, category)
CRP_clean$category <- relevel(factor(CRP_clean$category), ref = "NWMH")

log_vars <- c("log_CRP", "log_WBC", "log_NLR")
var_labels <- c(
  "log_CRP" = "log(CRP+0.1) (mg/L)",
  "log_WBC" = "log(WBC+0.1) (×10⁹/L)",
  "log_NLR" = "log(NLR+0.1) (Ratio)"
)

run_log_forest <- function(outcome_var) {
  model <- lm(as.formula(paste(outcome_var, "~ category + Age + Sex + ethnicity + education + Smoke + Alcohol")), 
              data = CRP_clean)

  res_df <- tidy(model, conf.int = TRUE) %>%
    filter(grepl("category", term)) %>%
    mutate(
      term = gsub("category", "", term),
      term = factor(term, levels = c("MUO", "NWMO", "MHO")),
      outcome = var_labels[outcome_var]
    )

  ref_row <- data.frame(
    term = "NWMH", 
    estimate = 0, 
    conf.low = 0, 
    conf.high = 0, 
    outcome = var_labels[outcome_var]
  )
  
  bind_rows(ref_row, res_df)
}

forest_data <- map_dfr(log_vars, run_log_forest) %>%
  mutate(
    term = factor(term, levels = c("MUO", "NWMO", "MHO", "NWMH")),
    significance = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      TRUE ~ "ns"
    )
  )

ggplot(forest_data, aes(x = estimate, y = term, color = term)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.6) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), 
                 height = 0.2, linewidth = 0.8, alpha = 0.8) +
  geom_point(size = 4, shape = 18) +

  geom_text(aes(label = significance, x = max(conf.high) + 0.1), 
            hjust = 0, color = "black", size = 4, fontface = "bold") +

  facet_wrap(~outcome, ncol = 1, scales = "free_x") +

  scale_color_manual(values = group_colors) +
  scale_x_continuous(breaks = seq(-2, 2, by = 0.5), name = "Beta Coefficient (95% CI)") +
  
  labs(
    title = "Association Between Metabolic Groups and Inflammatory Markers",
    subtitle = "",
    y = NULL
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray50"),
    strip.background = element_rect(fill = "gray95", color = NA),
    strip.text = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 12, color = "black"),
    panel.spacing = unit(2, "lines")
  )

run_emmeans <- function(outcome_var) {
  model <- lm(as.formula(paste(outcome_var, "~ category + Age + Sex")), 
              data = CRP_clean)
  emmeans(model, ~category) %>% 
    as.data.frame() %>% 
    mutate(
      outcome = case_when(
        outcome_var == "log_CRP" ~ "log(CRP+0.1) (mg/L)",
        outcome_var == "log_WBC" ~ "log(WBC+0.1) (×10⁹/L)",
        outcome_var == "log_NLR" ~ "log(NLR+0.1) (Ratio)"
      )
    )
}

emmeans_data <- map_dfr(c("log_CRP", "log_WBC", "log_NLR"), run_emmeans) %>%
  mutate(category = factor(category, levels = c("NWMH", "MHO", "NWMO", "MUO")))

axis_limits <- list(
  "log(CRP+0.1) (mg/L)" = c(0, 1.0),      
  "log(NLR+0.1) (Ratio)" = c(0.6, 0.9),     
  "log(WBC+0.1) (×10⁹/L)" = c(1.8, 2.1)   
)

axis_breaks <- list(
  "log(CRP+0.1) (mg/L)" = seq(0, 1.0, by = 0.2),
  "log(NLR+0.1) (Ratio)" = seq(0.6, 0.9, by = 0.1),
  "log(WBC+0.1) (×10⁹/L)" = seq(1.8, 2.1, by = 0.1)
)

ggplot(emmeans_data, aes(x = category, y = emmean, color = category)) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), 
                width = 0.15, linewidth = 0.8, alpha = 0.8) +
  geom_point(size = 3.5, shape = 16) +

  facet_wrap2(
    ~ outcome, 
    ncol = 3, 
    scales = "free_y",
    axes = "all",
    remove_labels = "none"
  ) +

  scale_y_continuous(
    name = "Adjusted Mean (95% CI)",
    sec.axis = dup_axis()
  ) +

  facetted_pos_scales(
    y = list(
      outcome == "log(CRP+0.1) (mg/L)" ~ scale_y_continuous(
        limits = axis_limits[["log(CRP+0.1) (mg/L)"]],
        breaks = axis_breaks[["log(CRP+0.1) (mg/L)"]]
      ),
      outcome == "log(NLR+0.1) (Ratio)" ~ scale_y_continuous(
        limits = axis_limits[["log(NLR+0.1) (Ratio)"]],
        breaks = axis_breaks[["log(NLR+0.1) (Ratio)"]]
      ),
      outcome == "log(WBC+0.1) (×10⁹/L)" ~ scale_y_continuous(
        limits = axis_limits[["log(WBC+0.1) (×10⁹/L)"]],
        breaks = axis_breaks[["log(WBC+0.1) (×10⁹/L)"]]
      )
    )
  ) +
  scale_color_manual(values = group_colors) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  labs(
    title = "Adjusted Mean Levels of Inflammatory Markers",
    x = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "gray40"),
    strip.background = element_rect(fill = "gray95", color = NA),
    strip.text = element_text(face = "bold", size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
    axis.title.y = element_text(size = 12, margin = margin(r = 10)),
    axis.text.y = element_text(size = 11),
    panel.grid.major.y = element_line(color = "gray90", linewidth = 0.3)
  )

cor_data <- CRP_clean %>%
  select(category, Age, log_CRP,log_WBC,log_NLR, BMI, sys_bp, dia_bp, HbA1c, FBG, TG, HDL) %>%
  group_by(category) %>%
  summarise(across(everything(), list(mean = mean, sd = sd), .names = "{.col}_{.fn}"))

cor_matrix <- CRP_clean %>%
  select(Age, Age, log_CRP,log_WBC,log_NLR, BMI, sys_bp, dia_bp, HbA1c, FBG, TG, HDL) %>%
  cor(use = "pairwise.complete.obs")

corrplot(cor_matrix, 
         method = "color",
         type = "upper",
         col = colorRampPalette(c("#053061", "#2166AC", "#4393C3", 
                                 "#92C5DE", "#D1E5F0", "#F7F7F7",
                                 "#FDDBC7", "#F4A582", "#D6604D", 
                                 "#B2182B", "#67001F"))(200),
         tl.col = "black",
         tl.srt = 45,
         addCoef.col = "black",
         number.cex = 0.7,
         mar = c(0, 0, 2, 0))
title("Correlation Matrix of Inflammatory Markers with Metabolic Parameters", 
      line = 1, cex.main = 1.2)

write.csv(CRP_clean,analysis_output("aging_phenotypes/CRP_clean.csv"),row.names = FALSE)
