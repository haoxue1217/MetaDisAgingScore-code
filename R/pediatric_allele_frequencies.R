data_four <- read_xlsx(file.path(ORIGINAL_DATA_ROOT, "bcams/genotype_phenotype_groups.xlsx"), sheet = "Sheet1")
data_four$Group <- factor(data_four[[5]], levels = c(1, 2, 3, 4), 
                          labels = c("NWMH", "MHO", "NWMO", "MUO"))

analyze_snp_clean <- function(data, snp_col) {
  clean_df <- data[!is.na(data[[snp_col]]) & !is.na(data$Group), ]
  valid_rows <- grepl("^[CG]+$", clean_df[[snp_col]])
  clean_df <- clean_df[valid_rows, ]
  alleles_list <- strsplit(as.character(clean_df[[snp_col]]), "")
  all_alleles <- unlist(alleles_list)
  all_groups <- rep(clean_df$Group, each = 2)
  con_table <- table(Allele = all_alleles, Group = all_groups)
  print(con_table)
  
  suppressWarnings({
    chi_res <- chisq.test(con_table)
    if(any(chi_res$expected < 5)) {
      fisher_res <- fisher.test(con_table, simulate.p.value = TRUE, B = 2000)
    }
  }) 
  return(con_table)
}

table_rs174548 <- analyze_snp_clean(data_four, "rs174548-G")
table_rs964184 <- analyze_snp_clean(data_four, "rs964184-C")
g_counts <- table_rs964184["G", ]
total_counts <- colSums(table_rs964184)

pairwise_res <- pairwise.prop.test(x = g_counts, n = total_counts, p.adjust.method = "none")
print(pairwise_res)

freq_table <- prop.table(table_rs964184, margin = 2) * 100
print(round(freq_table, 2))

plot_data <- data.frame(
  Group = factor(c("NWMH", "MHO", "NWMO", "MUO"), levels = c("NWMH", "MHO", "NWMO", "MUO")),
  G_Freq = as.numeric(freq_table["G", ])
)
p_matrix <- pairwise_res$p.value
sig_comparisons <- list()
sig_annotations <- c()

for (i in 1:nrow(p_matrix)) {
  for (j in 1:ncol(p_matrix)) {
    if (!is.na(p_matrix[i, j]) && p_matrix[i, j] < 0.05) {
      grp1 <- colnames(p_matrix)[j]
      grp2 <- rownames(p_matrix)[i]
      pval <- p_matrix[i, j]
      
      sig_comparisons[[length(sig_comparisons) + 1]] <- c(grp1, grp2)
      sig_annotations <- c(sig_annotations, ifelse(pval < 0.001, "P < 0.001", sprintf("P = %.3f", pval)))
    }
  }
}
group_colors <- c(
  "NWMH" = "#FFF3CA",  
  "MHO" = "#8C9FCA",   
  "NWMO" = "#F58383",  
  "MUO" = "#FB8C62"    
)

max_y <- max(plot_data$G_Freq)

p_final <- ggplot(plot_data, aes(x = Group, y = G_Freq, fill = Group)) +
  geom_bar(stat = "identity", width = 0.65, color = "black", linewidth = 0.8, alpha = 0.9) +
  scale_fill_manual(values = group_colors) +
  geom_text(aes(label = paste0(round(G_Freq, 1), "%")), vjust = -0.6, color = "black", fontface = "bold", size = 4.5, family = "serif") +
  labs(title = "Risk G-Allele Frequency of rs964184 across Phenotypes",
       subtitle = "",
       x = "Phenotype Group", 
       y = "G-Allele Frequency (%)") +
  theme_classic(base_size = 14) +
  theme(
    text = element_text(family = "serif"),
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    plot.subtitle = element_text(hjust = 0.5, size = 11, face = "italic", color = "grey40", margin = ggplot2::margin(b = 10)),
    axis.text.x = element_text(face = "bold", color = "black", size = 12),
    axis.text.y = element_text(face = "bold", color = "black"),
    axis.title.y = element_text(face = "bold", margin = ggplot2::margin(r = 10)),
    axis.line = element_line(color = "black", linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.8)
  )

if (length(sig_comparisons) > 0) {
  y_start <- max_y * 1.15
  step_size <- max_y * 0.08
  y_pos <- seq(y_start, by = step_size, length.out = length(sig_comparisons))
  
  p_final <- p_final + geom_signif(
    comparisons = sig_comparisons,
    annotations = sig_annotations,
    y_position = y_pos,
    textsize = 3.5, 
    fontface = "italic",
    family = "serif",
    vjust = -0.2, 
    tip_length = 0.02,
    color = "black",
    linewidth = 0.6
  ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0)), limits = c(0, max(y_pos) + step_size * 1.5))
} else {
  p_final <- p_final + scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
}

print(p_final)
ggsave(analysis_output("mdas/rs174548-BCAMS.pdf"), plot = p_final, width = 5, height = 8)
