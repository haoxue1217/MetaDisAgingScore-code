test_prob_matrix <- predict(final_model, X_test, reshape = TRUE)
colnames(test_prob_matrix) <- c("MHO", "MUO", "NWMH", "NWMO")

test_prob_unhealthy <- test_prob_matrix[, "MUO"] + test_prob_matrix[, "NWMO"]

true_unhealthy <- ifelse(test_data$category %in% c("MUO", "NWMO"), 1, 0)

cal_data_raw_overall <- data.frame(
  prob = test_prob_unhealthy,
  true = true_unhealthy
)

cal_data_overall <- cal_data_raw_overall %>%
  mutate(bin = cut(prob, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)) %>%
  group_by(bin) %>%
  summarise(
    n = n(),
    mean_pred = mean(prob),
    mean_obs = mean(true),
    se_obs = sqrt(mean_obs * (1 - mean_obs) / n)
  ) %>%
  filter(n >= 5)
# Brier Score
brier_score_overall <- mean((test_prob_unhealthy - true_unhealthy)^2)
p_cal_overall <- ggplot() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50", linewidth = 0.6) +
  geom_ribbon(data = cal_data_overall, 
              aes(x = mean_pred, ymin = pmax(0, mean_obs - 1.96 * se_obs), 
                  ymax = pmin(1, mean_obs + 1.96 * se_obs)),
              fill = "#2E86AB", alpha = 0.15) +
  geom_point(data = cal_data_overall, aes(x = mean_pred, y = mean_obs, size = n), 
             color = "#2E86AB") +
  geom_smooth(data = cal_data_raw_overall, aes(x = prob, y = true), 
              method = "loess", se = TRUE, color = "#A23B72", fill = "#A23B72", alpha = 0.2) +
  scale_size_continuous(range = c(2, 6)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    title = "Calibration Curve: Metabolic Health Classification",
    subtitle = paste0("Overall (NWMH+MHO vs NWMO+MUO) | Brier Score = ", round(brier_score_overall, 4)),
    x = "Predicted Probability",
    y = "Observed Proportion",
    size = "N per bin"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank()
  )

print(p_cal_overall)
#1.NWMO vs NWMH-----
sub_idx_nw <- which(test_data$category %in% c("NWMH", "NWMO"))
sub_prob_nw <- test_prob_matrix[sub_idx_nw, ]
sub_true_nw <- ifelse(test_data$category[sub_idx_nw] == "NWMO", 1, 0)
sub_prob_nwmo <- sub_prob_nw[, "NWMO"] / (sub_prob_nw[, "NWMH"] + sub_prob_nw[, "NWMO"])

brier_nw <- mean((sub_prob_nwmo - sub_true_nw)^2)
cat("Brier Score (NWMH vs NWMO):", round(brier_nw, 4), "\n")

cal_data_raw_nw <- data.frame(prob = sub_prob_nwmo, true = sub_true_nw)

cal_data_nw <- cal_data_raw_nw %>%
  mutate(bin = cut(prob, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)) %>%
  group_by(bin) %>%
  summarise(
    n = n(),
    mean_pred = mean(prob),
    mean_obs = mean(true)
  ) %>%
  filter(n >= 5)

p_cal_nw <- ggplot() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_point(data = cal_data_nw, aes(x = mean_pred, y = mean_obs, size = n), color = "#F58383") +
  geom_smooth(data = cal_data_raw_nw, aes(x = prob, y = true), 
              method = "loess", se = TRUE, color = "#E64B35", fill = "#E64B35", alpha = 0.2) +
  scale_size_continuous(range = c(2, 6)) +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title = "Calibration Curve: NWMH vs NWMO",
    subtitle = paste0("Brier Score = ", round(brier_nw, 4)),
    x = "Predicted Probability (NWMO)",
    y = "Observed Proportion (NWMO)"
  ) +
  theme_minimal(base_size = 13)

print(p_cal_nw)
#2.MUO vs MHO------
sub_idx_ob <- which(test_data$category %in% c("MHO", "MUO"))
sub_prob_ob <- test_prob_matrix[sub_idx_ob, ]
sub_true_ob <- ifelse(test_data$category[sub_idx_ob] == "MUO", 1, 0)
sub_prob_muo <- sub_prob_ob[, "MUO"] / (sub_prob_ob[, "MHO"] + sub_prob_ob[, "MUO"])

brier_ob <- mean((sub_prob_muo - sub_true_ob)^2)
cat("Brier Score (MHO vs MUO):", round(brier_ob, 4), "\n")

cal_data_raw_ob <- data.frame(prob = sub_prob_muo, true = sub_true_ob)

cal_data_ob <- cal_data_raw_ob %>%
  mutate(bin = cut(prob, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)) %>%
  group_by(bin) %>%
  summarise(
    n = n(),
    mean_pred = mean(prob),
    mean_obs = mean(true)
  ) %>%
  filter(n >= 5)

p_cal_ob <- ggplot() +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
  geom_point(data = cal_data_ob, aes(x = mean_pred, y = mean_obs, size = n), color = "#FB8C62") +
  geom_smooth(data = cal_data_raw_ob, aes(x = prob, y = true), 
              method = "loess", se = TRUE, color = "#E64B35", fill = "#E64B35", alpha = 0.2) +
  scale_size_continuous(range = c(2, 6)) +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title = "Calibration Curve: MHO vs MUO",
    subtitle = paste0("Brier Score = ", round(brier_ob, 4)),
    x = "Predicted Probability (MUO)",
    y = "Observed Proportion (MUO)"
  ) +
  theme_minimal(base_size = 13)

print(p_cal_ob)
ggsave(analysis_output("clinical_endpoints/Calibration_Overall.pdf"), 
       p_cal_overall, width = 8, height = 6)
ggsave(analysis_output("clinical_endpoints/Calibration_NWMO.pdf"), 
       p_cal_nw, width = 8, height = 6)
ggsave(analysis_output("clinical_endpoints/Calibration_MUO.pdf"), 
       p_cal_ob, width = 8, height = 6)
