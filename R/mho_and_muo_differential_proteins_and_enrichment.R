mho_vs_nwmh_up <- all_protein_diff[["MHO_vs_NWMH"]] %>% 
  filter(significant == TRUE, Log2FC > 0) %>% pull(Protein)
mho_vs_nwmh_down <- all_protein_diff[["MHO_vs_NWMH"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% pull(Protein)

mho_vs_muo_up <- all_protein_diff[["MHO_vs_MUO"]] %>% 
  filter(significant == TRUE, Log2FC > 0) %>% pull(Protein)
mho_vs_muo_down <- all_protein_diff[["MHO_vs_MUO"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% pull(Protein)

mho_down_nwmh_genes <- all_protein_diff[["MHO_vs_NWMH"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% 
  pull(Protein) %>%
  toupper()  

cat(sprintf("NWMO vs NWMH downregulated proteins: %d\n", length(mho_down_nwmh_genes)))

gene_ids <- bitr(mho_down_nwmh_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                 OrgDb = org.Hs.eg.db)
cat(sprintf("Mapped features: %d / %d\n", nrow(gene_ids), length(mho_down_nwmh_genes)))

go_enrich <- enrichGO(
  gene = gene_ids$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

if(nrow(go_enrich) > 0) {
  cat("\n=== GO Biological Process ===\n")
  print(head(go_enrich@result[, c("Description", "p.adjust", "Count")], 15))

  p_go <- dotplot(go_enrich, showCategory = 15, title = "MHO vs NWMH: Down-regulated Proteins GO-BP")
  print(p_go)
}

kegg_enrich <- enrichKEGG(
  gene = gene_ids$ENTREZID,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05
)

if(nrow(kegg_enrich) > 0) {
  cat("\n=== KEGG Pathways ===\n")
  print(kegg_enrich@result[, c("Description", "p.adjust", "Count")])
  
  p_kegg <- dotplot(kegg_enrich, showCategory = 10, title = "MHO vs NWMH: Down-regulated Proteins KEGG")
  print(p_kegg)
}

write.csv(go_enrich@result, paste0(save_dir, "MHO_Down_NWMH_GO_Enrichment.csv"), row.names = FALSE)

mho_down_muo_genes <- all_protein_diff[["MHO_vs_MUO"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% 
  pull(Protein) %>%
  toupper()  

cat(sprintf("NWMO vs MUO downregulated proteins: %d\n", length(mho_down_muo_genes)))

gene_ids <- bitr(mho_down_muo_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                 OrgDb = org.Hs.eg.db)
cat(sprintf("Mapped features: %d / %d\n", nrow(gene_ids), length(mho_down_muo_genes)))

go_enrich <- enrichGO(
  gene = gene_ids$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

if(nrow(go_enrich) > 0) {
  cat("\n=== GO Biological Process ===\n")
  print(head(go_enrich@result[, c("Description", "p.adjust", "Count")], 15))

  p_go <- dotplot(go_enrich, showCategory = 15, title = "MHO vs MUO: Down-regulated Proteins GO-BP")
  print(p_go)
}

kegg_enrich <- enrichKEGG(
  gene = gene_ids$ENTREZID,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05
)

if(nrow(kegg_enrich) > 0) {
  cat("\n=== KEGG Pathways ===\n")
  print(kegg_enrich@result[, c("Description", "p.adjust", "Count")])
  
  p_kegg <- dotplot(kegg_enrich, showCategory = 10, title = "MHO vs MUO: Down-regulated Proteins KEGG")
  print(p_kegg)
}

write.csv(go_enrich@result, paste0(save_dir, "MHO_Down_MUO_GO_Enrichment.csv"), row.names = FALSE)
comparisons <- list(
  "MUO_vs_NWMH" = c("MUO", "NWMH"),
  "MUO_vs_MHO" = c("MUO", "MHO")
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
      Mean_MUO = round(mean_g1, 4),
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
          paste0(save_dir, "MUO_vs_Others_Protein_Diff.csv"), row.names = FALSE)

muo_up_nwmh_genes <- all_protein_diff[["MUO_vs_NWMH"]] %>% 
  filter(significant == TRUE, Log2FC > 0) %>% 
  pull(Protein) %>%
  toupper()  
muo_down_nwmh_genes <- all_protein_diff[["MUO_vs_NWMH"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% 
  pull(Protein) %>%
  toupper()
cat(sprintf("MUO vs NWMH upregulated proteins: %d\n", length(muo_up_nwmh_genes)))
cat(sprintf("MUO vs NWMH downregulated proteins: %d\n", length(muo_down_nwmh_genes)))
muo_up_mho_genes <- all_protein_diff[["MUO_vs_MHO"]] %>% 
  filter(significant == TRUE, Log2FC > 0) %>% 
  pull(Protein) %>%
  toupper()  
muo_down_mho_genes <- all_protein_diff[["MUO_vs_MHO"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% 
  pull(Protein) %>%
  toupper()
cat(sprintf("MUO vs MHO upregulated proteins: %d\n", length(muo_up_mho_genes)))
cat(sprintf("MUO vs MHO downregulated proteins: %d\n", length(muo_down_mho_genes)))

gene_ids <- bitr(muo_up_mho_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                 OrgDb = org.Hs.eg.db)
cat(sprintf("Mapped features: %d / %d\n", nrow(gene_ids), length(muo_up_mho_genes)))

go_enrich <- enrichGO(
  gene = gene_ids$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

if(nrow(go_enrich) > 0) {
  cat("\n=== GO Biological Process ===\n")
  print(head(go_enrich@result[, c("Description", "p.adjust", "Count")], 15))

  p_go <- dotplot(go_enrich, showCategory = 15, title = "MUO vs MHO: Up-regulated Proteins GO-BP")
  print(p_go)
}

kegg_enrich <- enrichKEGG(
  gene = gene_ids$ENTREZID,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05
)

if(nrow(kegg_enrich) > 0) {
  cat("\n=== KEGG Pathways ===\n")
  print(kegg_enrich@result[, c("Description", "p.adjust", "Count")])
  
  p_kegg <- dotplot(kegg_enrich, showCategory = 10, title = "MUO vs NWMH: Up-regulated Proteins KEGG")
  print(p_kegg)
}

write.csv(go_enrich@result, paste0(save_dir, "MUO_Up_MHO_GO_Enrichment.csv"), row.names = FALSE)
