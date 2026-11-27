top30_features <- c(
  "p23494_i0", "p23454_i0", "adm", "glucose", "p23556_i0",
  "hgf", "p23627_i0", "il6", "optc", "dcxr",
  "ager", "p23456_i0", "p23470_i0", "slitrk2", "p23431_i0",
  "sfrp1", "met", "bag3", "p23604_i0", "slitrk1",
  "adgrg2", "xg", "scgb3a1", "p23631_i0", "dsg4",
  "nefl", "scg2", "c7", "ca14", "mmp12"
)

top30_available <- top30_features[top30_features %in% colnames(imputed_data)]
plot_data <- imputed_data %>%
  dplyr::select(eid, category, all_of(top30_available)) %>%
  filter(category %in% c("NWMH", "NWMO", "MHO", "MUO")) %>%
  mutate(category = factor(category, levels = c("NWMH", "MHO", "NWMO", "MUO")))
for(feat in top30_available) {
  plot_data[[feat]] <- scale(plot_data[[feat]])
}
comparisons <- list(
  "NWMO vs NWMH" = list(groups = c("NWMH", "NWMO"), color = "#F58383"),
  "MUO vs MHO"   = list(groups = c("MHO", "MUO"), color = "#8C9FCA")
)

all_results <- list()

for(comp_name in names(comparisons)) {
  comp <- comparisons[[comp_name]]
  g1 <- comp$groups[1]
  g2 <- comp$groups[2]
  
  sub_data <- plot_data %>% filter(category %in% c(g1, g2))

  comp_results <- list()
  
  for(feat in top30_available) {
    test <- wilcox.test(sub_data[[feat]] ~ sub_data$category)
    
    mean_g1 <- mean(sub_data[[feat]][sub_data$category == g1], na.rm = TRUE)
    mean_g2 <- mean(sub_data[[feat]][sub_data$category == g2], na.rm = TRUE)
    diff <- mean_g2 - mean_g1
    
    comp_results[[feat]] <- data.frame(
      Comparison = comp_name,
      Feature = feat,
      Mean_G1 = round(mean_g1, 3),
      Mean_G2 = round(mean_g2, 3),
      Diff = round(diff, 3),
      P_value = test$p.value,
      stringsAsFactors = FALSE
    )
  }
  
  comp_df <- do.call(rbind, comp_results) %>%
    mutate(
      P_adj = p.adjust(P_value, method = "BH"),
      Significance = case_when(
        P_adj < 0.001 ~ "***",
        P_adj < 0.01 ~ "**",
        P_adj < 0.05 ~ "*",
        TRUE ~ "ns"
      )
    ) %>%
    arrange(P_adj)
  
  all_results[[comp_name]] <- comp_df
  print(head(comp_df, 10))
}
final_results <- bind_rows(all_results)

feature_name_map <- c(

  "p23431_i0" = "VLDL diameter",
  "p23454_i0" = "MUFA/Total FA",
  "p23456_i0" = "Linoleic acid/Total FA",
  "p23470_i0" = "Glucose (NMR)",
  "p23494_i0" = "XXL-VLDL-TG",
  "p23556_i0" = "XL-HDL-FC",
  "p23604_i0" = "XS-VLDL-PL/Total lipids",
  "p23627_i0" = "S-LDL-FC/Total lipids",
  "p23631_i0" = "XL-HDL-CE/Total lipids",

  "adm" = "ADM",
  "hgf" = "HGF",
  "il6" = "IL6",
  "optc" = "OPTC",
  "dcxr" = "DCXR",
  "ager" = "AGER",
  "slitrk2" = "SLITRK2",
  "sfrp1" = "SFRP1",
  "met" = "MET",
  "bag3" = "BAG3",
  "slitrk1" = "SLITRK1",
  "adgrg2" = "ADGRG2",
  "xg" = "XG",
  "scgb3a1" = "SCGB3A1",
  "dsg4" = "DSG4",
  "nefl" = "NEFL",
  "scg2" = "SCG2",
  "c7" = "C7",
  "ca14" = "CA14",
  "mmp12" = "MMP12",

  "glucose" = "Glucose",
  "albumin" = "Albumin",
  "creatinine" = "Creatinine",
  "crp" = "CRP",
  "lncrp" = "ln(CRP)"
)
final_results <- final_results %>%
  mutate(
    Feature_Name = ifelse(Feature %in% names(feature_name_map),
                          feature_name_map[Feature],
                          toupper(Feature))
  )
unique_pairs <- final_results %>%
  dplyr::select(Feature, Feature_Name) %>%
  distinct()
write.csv(final_results,
          analysis_output("mdas/Top30_Features_Pairwise_Comparison.csv"),
          row.names = FALSE)
final_results <- final_results %>%
  mutate(
    Comparison_Label = case_when(
      Comparison == "NWMO vs NWMH" ~ "NWMO vs NWMH\n(Red = NWMO higher)",
      Comparison == "MUO vs MHO"   ~ "MUO vs MHO\n(Red = MUO higher)"
    )
  )

heatmap_data <- final_results %>%
  dplyr::select(Comparison_Label, Feature_Name, Diff) %>%
  tidyr::pivot_wider(names_from = Comparison_Label, values_from = Diff) %>%
  as.data.frame()

rownames(heatmap_data) <- heatmap_data$Feature_Name
heatmap_data$Feature_Name <- NULL

sig_data <- final_results %>%
  dplyr::select(Comparison_Label, Feature_Name, Significance) %>%
  tidyr::pivot_wider(names_from = Comparison_Label, values_from = Significance) %>%
  as.data.frame()

rownames(sig_data) <- sig_data$Feature_Name
sig_data$Feature_Name <- NULL
sig_matrix <- as.matrix(sig_data)

heatmap_data <- heatmap_data[order(-abs(heatmap_data[[1]])), ]
sig_matrix <- sig_matrix[rownames(heatmap_data), ]

max_abs <- max(abs(heatmap_data), na.rm = TRUE)
breaks <- seq(-max_abs, max_abs, length.out = 101)
colors <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100)
pheatmap(heatmap_data,
         cluster_rows = FALSE,
         cluster_cols = FALSE,
         color = colors,
         breaks = breaks,
         display_numbers = sig_matrix,
         number_color = "black",
         fontsize_number = 14,
         main = "Top 30 MDAS Features: Pairwise Differences",
         angle_col = 0,
         fontsize = 11,
         border_color = "white",
         legend_breaks = c(-max_abs, -max_abs/2, 0, max_abs/2, max_abs),
         legend_labels = c("Lower", "", "Equal", "", "Higher"),
         filename = analysis_output("mdas/Top30_Features_Heatmap_Labeled.pdf"),
         width = 9, height = 11)
