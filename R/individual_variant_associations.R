snps_to_test <- c("rs174548_G", "rs964184_G", "rs113408695_C")

merge <- merge %>%
  select(-any_of(snps_to_test)) %>% 
  left_join(final_df %>% select(eid, all_of(snps_to_test)), by = "eid")

cor_list_snp <- list()
for (snp in snps_to_test) {
  for (var in target_vars) {
    x_vec <- as.numeric(merge[[snp]])
    y_vec <- as.numeric(merge[[var]])
    
    if (sum(!is.na(y_vec) & !is.na(x_vec)) > 30) {
      tryCatch({
        test <- cor.test(x_vec, y_vec, method = "pearson", use = "complete.obs")
        cor_list_snp[[length(cor_list_snp) + 1]] <- data.frame(
          SNP = snp, 
          Variable = var, 
          Correlation = test$estimate, 
          P_value = test$p.value, 
          stringsAsFactors = FALSE
        )
      }, error = function(e) NULL)
    }
  }
}

snp_cor_df <- do.call(rbind, cor_list_snp)

snp_cor_df <- snp_cor_df %>%
  group_by(SNP) %>%
  mutate(FDR = p.adjust(P_value, method = "BH")) %>%
  ungroup()

snp_cor_df$Significance <- cut(snp_cor_df$FDR, 
                               breaks = c(-Inf, 0.001, 0.01, 0.05, Inf), 
                               labels = c("***", "**", "*", ""))

sig_vars <- snp_cor_df %>%
  filter(FDR < 0.05 & abs(Correlation) > 0.02) %>%
  pull(Variable) %>% unique()

plot_heat_df <- snp_cor_df %>%
  filter(Variable %in% sig_vars) %>%
  mutate(
    Clean_Name = case_when(
      sub("_i0", "", Variable) %in% names(metabo_map) ~ metabo_map[sub("_i0", "", Variable)],
      Variable == "metabolic_aging_score" ~ "MetaboAging Score",
      Variable == "crp_mg_dl" ~ "CRP",
      Variable == "creatinine_umol" ~ "Creatinine",
      Variable == "albumin" ~ "Albumin",
      Variable == "glucose" ~ "Glucose",
      Variable == "wbc" ~ "WBC",
      TRUE ~ toupper(Variable) 
    ),
    SNP_Label = case_when(
      SNP == "rs174548_G" ~ "rs174548-G\n(FADS1/2)",
      SNP == "rs964184_G" ~ "rs964184-G\n(ZNF259/APOA5)",
      SNP == "rs113408695_C" ~ "rs113408695-C\n(ABCA9)"
    )
  )

var_order <- plot_heat_df %>%
  filter(SNP == "rs964184_G") %>%
  arrange(Correlation) %>%
  pull(Clean_Name) %>%
  unique() 

plot_heat_df$Clean_Name <- factor(plot_heat_df$Clean_Name, levels = var_order)
plot_heat_df$SNP_Label <- factor(plot_heat_df$SNP_Label, 
                                 levels = c("rs174548-G\n(FADS1/2)", "rs964184-G\n(ZNF259/APOA5)", "rs113408695-C\n(ABCA9)"))

p_heatmap <- ggplot(plot_heat_df, aes(x = SNP_Label, y = Clean_Name, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 1) + 
  geom_text(aes(label = Significance), color = "black", size = 5, vjust = 0.7, fontface = "bold", family = "serif") +
  scale_fill_gradient2(low = "#4DBBD5", mid = "white", high = "#E64B35", midpoint = 0,
                       name = "Pearson r", 
                       limits = c(min(plot_heat_df$Correlation)*1.1, max(plot_heat_df$Correlation)*1.1)) +
  labs(title = "Individual Genomic Loci vs. Multi-omics Profile",
       subtitle = "",
       x = "Genomic Risk Loci", y = NULL) +
  scale_x_discrete(position = "top") + 
  theme_minimal(base_size = 14) +
  theme(
    text = element_text(family = "serif"),
    axis.text.y = element_text(face = "bold", color = "black", size = 11),
    axis.text.x.top = element_text(face = "bold", color = "black", size = 12, margin = ggplot2::margin(b = 10)),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16, margin = ggplot2::margin(b = 8)),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "grey40", margin = ggplot2::margin(b = 20)),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 11)
  )

print(p_heatmap)
ggsave(analysis_output("mdas/Individual_loci_SNP.pdf"), plot = p_heatmap, width = 6, height = 10)
