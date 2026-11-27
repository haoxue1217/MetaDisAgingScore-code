cv_data <- cox_analysis %>%
  filter(!is.na(category)) %>%
  rename(cv_score = MDAS_v2_INT)

plot_single_roc <- function(cv_df, ref_group, pos_group, title_suffix) {
  sub_idx <- which(cv_df$category %in% c(ref_group, pos_group))
  sub_data <- cv_df[sub_idx, ]
  sub_y_binary <- ifelse(sub_data$category == pos_group, 1, 0)
  
  roc_obj <- roc(response = sub_y_binary, 
                 predictor = sub_data$cv_score,
                 levels = c(0, 1),
                 direction = "<", 
                 quiet = TRUE)
  
  roc_coords <- coords(roc_obj, "best", ret = c("threshold", "specificity", "sensitivity"), best.method = "youden")
  if(is.data.frame(roc_coords)) roc_coords <- roc_coords[1, ]
  ciobj <- ci.se(roc_obj, specificities = seq(0, 1, l = 25))
  dat.ci <- data.frame(x = as.numeric(rownames(ciobj)), lower = ciobj[, 1], upper = ciobj[, 3])
  roc_data <- data.frame(Sensitivity = roc_obj$sensitivities, Specificity = roc_obj$specificities)
  
  p <- ggplot() +
    geom_ribbon(data = dat.ci, aes(x = 1 - x, ymin = lower, ymax = upper), 
                fill = "#2E86AB", alpha = 0.15) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray60") +
    geom_line(data = roc_data, aes(x = 1 - Specificity, y = Sensitivity), 
              color = "#2E86AB", linewidth = 1.2) +
    geom_point(aes(x = 1 - roc_coords$specificity, y = roc_coords$sensitivity), 
               color = "#A23B72", size = 3, shape = 21, fill = "white", stroke = 1.5) +
    annotate("label", x = 0.6, y = 0.2, 
             label = sprintf("AUC: %.3f\n95%% CI: %.3f-%.3f", 
                             auc(roc_obj), ci.auc(roc_obj)[1], ci.auc(roc_obj)[3]),
             size = 4.5, fontface = "bold", fill = "white", label.size = NA, family = "serif") +
    labs(title = paste("MDAS v2:", title_suffix),
         subtitle = paste(ref_group, "vs", pos_group),
         x = "1 - Specificity", y = "Sensitivity") +
    coord_fixed() + 
    theme_bw(base_size = 14, base_family = "serif") +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5, color = "grey30")
    )
  return(list(plot = p, auc = auc(roc_obj)))
}

res_healthy <- plot_single_roc(
  cv_df = cv_data %>% 
    mutate(category = ifelse(category %in% c("MUO", "NWMO"), "Unhealthy", "Healthy")),
  ref_group = "Healthy", pos_group = "Unhealthy", 
  title_suffix = "Metabolically Healthy vs Unhealthy"
)
# 2. MHO vs MUO
res_mho_muo <- plot_single_roc(
  cv_df = cv_data, 
  ref_group = "MHO", pos_group = "MUO", 
  title_suffix = "MHO vs MUO"
)
# 3. NWMH vs NWMO
res_nwmh_nwmo <- plot_single_roc(
  cv_df = cv_data, 
  ref_group = "NWMH", pos_group = "NWMO", 
  title_suffix = "NWMH vs NWMO"
)
print(res_healthy$plot)
ggsave(analysis_output("mdas/MDAS_v2_ROC_Healthy.pdf"), 
       res_healthy$plot, width = 10, height = 6)
ggsave(analysis_output("mdas/MDAS_v2_ROC_MHOvsMUO.pdf"), 
       res_mho_muo$plot, width = 10, height = 6)
ggsave(analysis_output("mdas/MDAS_v2_ROC_NWMHvsNWMO.pdf"), 
       res_nwmh_nwmo$plot, width = 10, height = 6)
