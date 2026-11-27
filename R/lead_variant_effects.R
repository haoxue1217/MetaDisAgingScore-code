data1 <- fread(file.path(ORIGINAL_DATA_ROOT, "genetic_scores/data_participant.csv"))
snps_final<- read.csv(file.path(ORIGINAL_DATA_ROOT, "gwas/Addictive/snps_final.csv"))
snps_final <- snps_final %>%
  left_join(data1 %>% dplyr::select(eid, p22000), by = "eid")
chr11 <- read.table(file.path(ORIGINAL_DATA_ROOT, "gwas/Addictive/chrom11_additive.raw"), header = TRUE)
chr17 <- read.table(file.path(ORIGINAL_DATA_ROOT, "gwas/Addictive/chrom17_additive.raw"), header = TRUE)
chr11$rs964184_G <- 2 - chr11$rs964184_C
snps_11 <- chr11[, c("IID", "rs174548_G", "rs964184_G")] 
snps_17 <- chr17[, c("IID", "rs113408695_C")]

snps_all <- merge(snps_11, snps_17, by = "IID")
final_df <- merge(snps_final, snps_all, by.x = "eid", by.y = "IID")
final_df <- final_df %>%
  left_join(merge %>% dplyr::select(eid, metabolic_aging_score), by = "eid")
final_df <- final_df %>%
  dplyr::select(-ends_with(".y")) %>%
  rename_with(~gsub("\\.x$", "", .), ends_with(".x"))
full_model <- lm(metabolic_aging_score ~ rs174548_G + rs964184_G + rs113408695_C + 
                 Age + Sex + Smoke + Alcohol + batch + PCA1 + PCA2 + PCA3 + PCA4 + PCA5, 
                 data = final_df)

summary_stats <- summary(full_model)
print(summary_stats)
coef_data <- as.data.frame(summary_stats$coefficients)
snp_names <- c("rs174548_G", "rs964184_G", "rs113408695_C") 
plot_df <- coef_data[snp_names, ]
plot_df$SNP <- rownames(plot_df)
colnames(plot_df) <- c("Beta", "SE", "t", "P", "SNP")

plot_df <- plot_df %>%
  mutate(
    low = Beta - 1.96 * SE, 
    high = Beta + 1.96 * SE,
    Gene_Label = case_when(
      SNP == "rs174548_G" ~ "rs174548-G (FADS1/2)",
      SNP == "rs964184_G" ~ "rs964184-G (ZNF259/APOA5)",
      SNP == "rs113408695_C" ~ "rs113408695-C (ABCA9)"
    )
  )

model_reduced <- lm(metabolic_aging_score ~ Age + Sex + Smoke + Alcohol + batch + PCA1 + PCA2 + PCA3 + PCA4 + PCA5, 
                    data = final_df)
incremental_r2 <- (summary(full_model)$r.squared - summary(model_reduced)$r.squared) * 100
r2_label <- paste0("Total Incremental R²: ", round(incremental_r2, 4), "%")
p1 <- ggplot(plot_df, aes(x = reorder(Gene_Label, Beta), y = Beta)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.8) +
  geom_errorbar(aes(ymin = low, ymax = high), width = 0.15, linewidth = 1, color = "#DC0000") +
  geom_point(size = 4, fill = "#DC0000", color = "white", shape = 21, stroke = 1) +
  geom_text(aes(label = paste0("P = ", formatC(P, format = "e", digits = 2))), 
            hjust = -0.3, vjust = -0.6, size = 4, fontface = "bold", family = "serif") +
  coord_flip() +
  theme_classic(base_size = 14) +
  annotate("text", x = 0.6, y = max(plot_df$high) * 0.8, label = r2_label, 
           hjust = 0, vjust = 0, fontface = "italic", size = 4.5, family = "serif") +
  labs(title = "Genetic Impact on MDAS Score",
       subtitle = "",
       x = NULL, 
       y = "Effect Size (Beta per risk allele)") +
  theme(
    text = element_text(family = "serif"),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.8),
    axis.text.x = element_text(face = "bold", color = "black", size = 12),
    axis.text.y = element_text(face = "bold", color = "black", size = 13),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    plot.subtitle = element_text(hjust = 0.5, color = "grey40", size = 12, margin = ggplot2::margin(b=15)),
    plot.margin = ggplot2::margin(t = 15, r = 30, b = 15, l = 15)
  )

print(p1)
ggsave(analysis_output("mdas/Lead_SNPs_forestplot.pdf"), plot = p1, width = 12, height = 4)
