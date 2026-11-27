icd_file_path <- file.path(ORIGINAL_DATA_ROOT, "clinical_endpoints/ICD10_date_inpatient_record_250307.csv")
icd_records <- read.csv(icd_file_path)

chronic_dict <- c(

  "D80", "D81", "D82", "D83", "D84", "D86", "D89", "E08", "E09", "E10", "E11", "E12", "E13", "E66", "E85",

  "G09", "G20", "G30", "G31", "G32", "G35", "G36", "G37", "G40", "G45", "G46", "G65", "G70", "G72",

  "I00", "I01", "I02", "I05", "I06", "I07", "I08", "I09", "I11", "I12", "I13", "I20", "I21", "I22", "I24", "I25", 
  "I27", "I28", "I34", "I35", "I36", "I37", "I44", "I45", "I47", "I48", "I49", "I50", "I51", "I60", "I61", "I62", 
  "I63", "I67", "I68", "I69", "I70", "I71", "I72", "I73", "I74", "I77", "I79",

  "J40", "J41", "J42", "J43", "J44", "J45", "J47", "J60", "J61", "J62", "J63", "J64", "J65", "J66", "J67", "J68", 
  "J69", "J70", "J82", "J84", "J96", "J98", "J99",

  "K70", "K71", "K72", "K73", "K74", "K75", "K76", "B18", "B19",

  "M05", "M06", "M30", "M31", "M32", "M33", "M34", "M35", "M94",

  "N00", "N01", "N03", "N04", "N05", "N18", "N19", "N26", "N27"
)

icd_records_clean <- icd_records %>%
  mutate(ICD3 = substr(ICD10_record, 1, 3)) %>%
  filter(ICD3 %in% chronic_dict)

disease_counts <- icd_records_clean %>%
  group_by(ID) %>%
  summarise(n_icd_records = n()) %>%
  rename(eid = ID)

cox_analysis <- cox_analysis %>%
  select(-any_of(c("n_icd_records", "n_pre_records", "pre_burden_group"))) %>% 
  left_join(disease_counts, by = "eid") %>%
  mutate(n_icd_records = ifelse(is.na(n_icd_records), 0, n_icd_records))
summary(cox_analysis$n_icd_records)

icd_with_baseline <- icd_records_clean %>%
  inner_join(cox_analysis %>% select(eid, assessment_date), by = c("ID" = "eid")) %>%
  mutate(
    diagnosis_time = as.Date(diagnosis_time),
    assessment_date = as.Date(assessment_date),
    is_pre_baseline = ifelse(diagnosis_time < assessment_date, 1, 0)
  )
pre_baseline_counts <- icd_with_baseline %>%
  group_by(ID) %>%
  summarise(n_pre_records = sum(is_pre_baseline)) %>%
  rename(eid = ID)
cox_analysis <- cox_analysis %>%
  left_join(pre_baseline_counts, by = "eid") %>%
  mutate(n_pre_records = ifelse(is.na(n_pre_records), 0, n_pre_records))

cox_analysis <- cox_analysis %>%
  mutate(pre_burden_group = case_when(
    n_pre_records == 0 ~ "0",
    n_pre_records == 1 ~ "1",
    n_pre_records == 2 ~ "2",
    n_pre_records == 3 ~ "3",
    n_pre_records >= 4 ~ ">4" 
  )) %>%
  mutate(pre_burden_group = factor(pre_burden_group, 
                                   levels = c("0", "1", "2", "3", ">4")))

plot_data <- cox_analysis %>%
  filter(!is.na(pre_burden_group), !is.na(MDAS_v2_INT)) %>%
  mutate(pre_burden_group = factor(pre_burden_group, 
                                   levels = c("0", "1", "2", "3", ">4")))

lm_model <- lm(MDAS_v2_INT ~ pre_burden_group + Age + Sex + education + Smoke + Alcohol, data = plot_data)
emms <- emmeans(lm_model, ~ pre_burden_group)
cld_result <- cld(emms, Letters = letters, adjust = "tukey", alpha = 0.05)
letter_data <- data.frame(
  pre_burden_group = cld_result$pre_burden_group,
  letter = trimws(cld_result$.group)
)

summary_stats <- plot_data %>%
  group_by(pre_burden_group) %>%
  summarise(
    y_position = max(MDAS_v2_INT, na.rm = TRUE) + 0.5, 
    .groups = 'drop'
  )
letter_data <- letter_data %>%
  left_join(summary_stats, by = "pre_burden_group")

burden_colors <- c(
  "0"   = "#A8DADC",  
  "1"   = "#F4A261",  
  "2"   = "#E76F51",  
  "3"   = "#D62828", 
  ">4"  = "#780000"  
)

p_burden <- ggplot(data = plot_data, aes(x = pre_burden_group, y = MDAS_v2_INT, fill = pre_burden_group)) +
  geom_half_violin(side = "r", alpha = 0.6, color = NA, trim = TRUE, scale = "width", 
                   width = 0.6, position = position_nudge(x = 0.02)) +
  geom_half_boxplot(side = "l", width = 0.15, outlier.shape = NA, alpha = 0.95, 
                    color = "black", linewidth = 0.6,
                    position = position_nudge(x = -0.02)) +
  geom_text(data = letter_data,
            aes(x = pre_burden_group, y = y_position, label = letter),
            size = 5.5, fontface = "bold", color = "black", inherit.aes = FALSE) +
  scale_fill_manual(values = burden_colors) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(
    y = "MDAS v2 (INT)", 
    x = "Number of Pre-baseline ICD-10 Records", 
    title = "Aging Score by Pre-baseline Disease Burden",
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

print(p_burden)
ggsave(analysis_output("mdas/MDAS_v2_diseaseburden.pdf"), p_burden, width = 8, height = 8)
