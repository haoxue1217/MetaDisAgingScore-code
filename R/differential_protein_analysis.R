protein_cols <- colnames(imputed_data)[14:141]
diff_data <- imputed_data %>%
  left_join(cox_analysis %>% dplyr::select(eid, MDAS_v2_INT), by = "eid") %>%
  filter(!is.na(category))  
print(table(diff_data$category))

comparisons <- list(
  "NWMO_vs_NWMH" = c("NWMO", "NWMH"),
  "NWMO_vs_MHO"  = c("NWMO", "MHO"),
  "NWMO_vs_MUO"  = c("NWMO", "MUO")
)
all_protein_diff <- list()

for(comp_name in names(comparisons)) {
  
  group1 <- comparisons[[comp_name]][1]
  group2 <- comparisons[[comp_name]][2]

  sub_data <- diff_data %>% filter(category %in% c(group1, group2))
  idx_g1 <- sub_data$category == group1
  idx_g2 <- sub_data$category == group2
  
  protein_diff <- data.frame()
  
  for(prot in protein_cols) {
    if(!prot %in% colnames(sub_data)) next
    
    g1_vals <- sub_data[[prot]][idx_g1]
    g2_vals <- sub_data[[prot]][idx_g2]
    
    g1_vals <- g1_vals[!is.na(g1_vals)]
    g2_vals <- g2_vals[!is.na(g2_vals)]
    
    if(length(g1_vals) < 30 | length(g2_vals) < 30) next
    
    mean_g1 <- mean(g1_vals)
    mean_g2 <- mean(g2_vals)
    if(mean_g1 <= 0 | mean_g2 <= 0) next
    
    test <- tryCatch(t.test(g1_vals, g2_vals), error = function(e) NULL)
    if(is.null(test)) next
    
    protein_diff <- rbind(protein_diff, data.frame(
      Protein = prot,
      Mean_NWMO = round(mean_g1, 4),
      Mean_Comparison = round(mean_g2, 4),
      Comparison = paste(group1, "vs", group2),
      Log2FC = round(log2(mean_g1 / mean_g2), 4),
      P_value = test$p.value,
      stringsAsFactors = FALSE
    ))
  }
  if(nrow(protein_diff) == 0) {
    next
  }

  protein_diff$FDR <- p.adjust(protein_diff$P_value, method = "BH")
  protein_diff$significant <- protein_diff$FDR < 0.05 & abs(protein_diff$Log2FC) > 0.2
  n_sig <- sum(protein_diff$significant, na.rm = TRUE)
  cat(sprintf("Differentially abundant proteins: %d / %d\n", n_sig, nrow(protein_diff)))
  if(n_sig > 0) {
    print(head(protein_diff[protein_diff$significant & protein_diff$Log2FC > 0, 
                            c("Protein", "Log2FC", "FDR")], 10))
    print(head(protein_diff[protein_diff$significant & protein_diff$Log2FC < 0, 
                            c("Protein", "Log2FC", "FDR")], 10))
  }
  all_protein_diff[[comp_name]] <- protein_diff
}
final_protein_diff <- bind_rows(all_protein_diff)
save_dir <- file.path(OUTPUT_ROOT, "mdas/")
dir.create(save_dir, recursive=TRUE, showWarnings=FALSE)

write.csv(final_protein_diff,
          paste0(save_dir, "NWMO_vs_Others_Protein_Diff.csv"), row.names = FALSE)
