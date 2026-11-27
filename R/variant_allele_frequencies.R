final_df$category <- factor(final_df$category, levels = c("NWMH", "MHO", "NWMO", "MUO"))
analyze_snp_numeric <- function(df, snp_col, group_col) {
  clean_df <- df[!is.na(df[[snp_col]]) & !is.na(df[[group_col]]), ]
  allele_name <- sub(".*_", "", snp_col) 
  other_allele <- "Other"
  results_list <- lapply(levels(clean_df[[group_col]]), function(g) {
    sub_df <- clean_df[clean_df[[group_col]] == g, ]
    n_total <- nrow(sub_df)
    count_risk <- sum(sub_df[[snp_col]])
    count_other <- (2 * n_total) - count_risk
    return(c(risk = count_risk, other = count_other))
  })
  con_table <- do.call(cbind, results_list)
  rownames(con_table) <- c(allele_name, other_allele)
  colnames(con_table) <- levels(clean_df[[group_col]])
  print(con_table)
  global_p <- chisq.test(con_table)$p.value
  p_label <- ifelse(global_p < 0.001, "Global P < 0.001", paste0("Global P = ", signif(global_p, 3)))
  risk_counts <- con_table[1, ]
  total_alleles <- colSums(con_table)
  pairwise_p <- pairwise.prop.test(x = risk_counts, n = total_alleles, p.adjust.method = "none")
  print(pairwise_p$p.value)
  risk_freqs <- (risk_counts / total_alleles) * 100
  plot_data <- data.frame(
    Group = factor(names(risk_freqs), levels = names(risk_freqs)),
    Freq = as.numeric(risk_freqs)
  )
  group_colors <- c(
    "NWMH" = "#FFF3CA",  
    "MHO"  = "#8C9FCA",   
    "NWMO" = "#F58383",  
    "MUO"  = "#FB8C62"    
  )
  p <- ggplot(plot_data, aes(x = Group, y = Freq, fill = Group)) +
    geom_bar(stat = "identity", width = 0.65, color = "black", linewidth = 0.8, alpha = 0.9) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    scale_fill_manual(values = group_colors) +
    geom_text(aes(label = sprintf("%.1f%%", Freq)), vjust = -0.8, fontface = "bold", size = 4.5, family = "serif") +
    labs(
      title = paste("Risk Allele Frequency:", snp_col),
      subtitle = p_label,
      x = NULL, 
      y = paste("Allele Frequency of", allele_name, "(%)")
    ) +
    theme_classic(base_size = 14) +
    theme(
      text = element_text(family = "serif"),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 15),
      plot.subtitle = element_text(hjust = 0.5, face = "italic", color = "grey30", margin = ggplot2::margin(b = 15)),
      axis.title.y = element_text(face = "bold", margin = ggplot2::margin(r = 10)),
      axis.text.x = element_text(face = "bold", color = "black", size = 12),
      axis.text.y = element_text(face = "bold", color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.8),
      axis.ticks = element_line(color = "black", linewidth = 0.8),
      legend.position = "none",
      plot.margin = ggplot2::margin(15, 15, 15, 15)
    )
    
  return(list(plot = p, table = con_table, p_matrix = pairwise_p$p.value))
}

res1 <- analyze_snp_numeric(final_df, "rs174548_G", "category")
ggsave(analysis_output("mdas/rs174548-G-UKBB.pdf"), plot = res1$plot, width = 5, height = 8, device = cairo_pdf)
res2 <- analyze_snp_numeric(final_df, "rs964184_G", "category")
ggsave(analysis_output("mdas/rs964184-G-UKBB.pdf"), plot = res2$plot, width = 5, height = 8, device = cairo_pdf)
res3 <- analyze_snp_numeric(final_df, "rs113408695_C", "category")
ggsave(analysis_output("mdas/rs113408695-C-UKBB.pdf"), plot = res3$plot, width = 5, height = 8, device = cairo_pdf)
