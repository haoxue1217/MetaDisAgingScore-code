nwmo_vs_nwmh_up <- all_protein_diff[["NWMO_vs_NWMH"]] %>% 
  filter(significant == TRUE, Log2FC > 0) %>% pull(Protein)
nwmo_vs_nwmh_down <- all_protein_diff[["NWMO_vs_NWMH"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% pull(Protein)
nwmo_vs_mho_up <- all_protein_diff[["NWMO_vs_MHO"]] %>% 
  filter(significant == TRUE, Log2FC > 0) %>% pull(Protein)
nwmo_vs_mho_down <- all_protein_diff[["NWMO_vs_MHO"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% pull(Protein)
nwmo_vs_muo_up <- all_protein_diff[["NWMO_vs_MUO"]] %>% 
  filter(significant == TRUE, Log2FC > 0) %>% pull(Protein)
nwmo_vs_muo_down <- all_protein_diff[["NWMO_vs_MUO"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% pull(Protein)

up_all_three <- Reduce(intersect, list(nwmo_vs_nwmh_up, nwmo_vs_mho_up, nwmo_vs_muo_up))
cat(sprintf("\nUpregulated in all three contrasts: %d\n", length(up_all_three)))
if(length(up_all_three) > 0) print(up_all_three)

up_nwmh_mho <- intersect(nwmo_vs_nwmh_up, nwmo_vs_mho_up)
up_nwmh_mho_only <- setdiff(up_nwmh_mho, nwmo_vs_muo_up)
cat(sprintf("NWMO vs NWMH & MHO Upregulated (excluding MUO): %d\n", length(up_nwmh_mho_only)))
if(length(up_nwmh_mho_only) > 0) print(up_nwmh_mho_only)
#"areg"/"krt19"/"reg3g"/"tff3"/"tnc"/"wfdc2"

nwmo_up_genes <- all_protein_diff[["NWMO_vs_NWMH"]] %>% 
  filter(significant == TRUE, Log2FC > 0) %>% 
  pull(Protein) %>%
  toupper()  

cat(sprintf("NWMO vs NWMH upregulated proteins: %d\n", length(nwmo_up_genes)))

gene_ids <- bitr(nwmo_up_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                 OrgDb = org.Hs.eg.db)
cat(sprintf("Mapped features: %d / %d\n", nrow(gene_ids), length(nwmo_up_genes)))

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

  p_go <- dotplot(go_enrich, showCategory = 15, title = "NWMO vs NWMH: Up-regulated Proteins GO-BP")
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
  
  p_kegg <- dotplot(kegg_enrich, showCategory = 10, title = "NWMO vs NWMH: Up-regulated Proteins KEGG")
  print(p_kegg)
}

write.csv(go_enrich@result, paste0(save_dir, "NWMO_UP_GO_Enrichment.csv"), row.names = FALSE)
ggsave(paste0(save_dir, "NWMO_UP_GO_Bubble.pdf"), p_go, width = 10, height = 7)

go_results <- data.frame(
  Pathway = c(

    "neuron projection regeneration",
    "peripheral nervous system axon regeneration",
    "axon regeneration",
    "regeneration",
    "response to axon injury",

    "positive regulation of keratinocyte proliferation",
    "regulation of keratinocyte proliferation",
    "keratinocyte proliferation",
    "intermediate filament organization",
    "intermediate filament cytoskeleton organization",

    "negative regulation of anoikis",
    "regulation of anoikis",
    "anoikis",

    "response to glucocorticoid",
    "response to corticosteroid",
    "acute-phase response",
    "antimicrobial humoral response",
    "defense response to bacterium",
    "O-glycan processing"
  ),
  Category = c(
    rep("Tissue Injury and Regeneration", 5),
    rep("Epithelial Barrier Dysfunction", 5),
    rep("Anoikis Resistance", 3),
    rep("Immune-Inflammatory-Hormonal", 6)
  ),
  Count = c(2, 2, 2, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 2, 1),
  stringsAsFactors = FALSE
)

go_results$Category <- factor(go_results$Category, 
  levels = c("Tissue Injury and Regeneration", "Epithelial Barrier Dysfunction",
             "Anoikis Resistance", "Immune-Inflammatory-Hormonal"))

go_results$Pathway <- factor(go_results$Pathway, levels = rev(go_results$Pathway))

category_colors <- c(
  "Tissue Injury and Regeneration" = "#BD9AAD",
  "Epithelial Barrier Dysfunction" = "#9CB0C3",
  "Anoikis Resistance" = "#F39B7F",
  "Immune-Inflammatory-Hormonal" = "#7C9D9788"
)

p_go <- ggplot(go_results, aes(x = Count, y = Pathway, fill = Category)) +
  geom_col(width = 0.7, alpha = 0.9) +
  scale_fill_manual(values = category_colors) +
  scale_x_continuous(breaks = 1:4, expand = c(0, 0), limits = c(0, 4)) +
  facet_wrap(~ Category, scales = "free_y", ncol = 1, strip.position = "right") +
  labs(
    title = "GO Biological Process Enrichment: NWMO vs NWMH Up-regulated Proteins",
    subtitle = "",
    x = "Gene Count",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold", size = 10),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "grey40", hjust = 0.5),
    axis.text.y = element_text(size = 9)
  )

print(p_go)
ggsave(analysis_output("mdas/NWMO_GO_up-regulated.pdf"), p_go, width = 8, height = 8)

kegg_results <- data.frame(
  Pathway = c(
    "Mucin type O-glycan biosynthesis",
    "Other types of O-glycan biosynthesis",
    "JAK-STAT signaling pathway",
    "PI3K-Akt signaling pathway",
    "Inflammatory bowel disease",
    "ErbB signaling pathway",
    "ECM-receptor interaction",
    "Pancreatic secretion",
    "Th17 cell differentiation",
    "Integrin signaling",
    "Hippo signaling pathway",
    "Focal adhesion",
    "Cytokine-cytokine receptor interaction",
    "MAPK signaling pathway"
  ),
  P_value = c(0.0008, 0.0008, 0.011, 0.030, 0.034, 0.034, 0.034, 0.034, 0.034, 0.046, 0.046, 0.062, 0.082, 0.082),
  Count = c(2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1),
  stringsAsFactors = FALSE
)

kegg_results$Pathway <- factor(kegg_results$Pathway, levels = rev(kegg_results$Pathway))
kegg_results$neg_log10_P <- -log10(kegg_results$P_value)
kegg_results$Count_label <- factor(kegg_results$Count, levels = c(1, 2))

kegg_results$Significance <- ifelse(kegg_results$P_value < 0.01, "P < 0.01",
                                     ifelse(kegg_results$P_value < 0.05, "P < 0.05", "P ≥ 0.05"))

p_kegg <- ggplot(kegg_results, aes(x = Count, y = Pathway)) +
  geom_point(aes(size = Count_label, fill = neg_log10_P), 
             shape = 21, color = "grey40", stroke = 0.5) +
  scale_size_manual(values = c("1" = 5, "2" = 8), name = "Gene Count") +
  scale_fill_gradient(low = "#4575b4", high = "#d73027", name = "-log10(P)") +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey70") +
  scale_x_continuous(breaks = c(1, 2), limits = c(0.5, 2.5)) +
  labs(
    title = "KEGG Pathway Enrichment: NWMO vs NWMH Up-regulated Proteins",
    subtitle = "",
    x = "Gene Count",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "grey40", hjust = 0.5),
    legend.position = "right",
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10)
  )

print(p_kegg)
ggsave(analysis_output("mdas/NWMO_KEGG_up-regulated.pdf"), p_kegg, width = 6, height = 8)

nodes_string <- data.frame(
  name = c("AREG", "IL22", "IL6", "REG3G", "TNC", "KRT19", "TFF3", "WFDC2", "GALNT5", "GALNT7"),
  category = c(
    "ECM/Fibrosis", "Inflammation", "Inflammation", "Pancreatic",
    "ECM/Fibrosis", "ECM/Fibrosis", "Gut Barrier", "ECM/Fibrosis",
    "Gut Barrier", "Gut Barrier"
  ),
  stringsAsFactors = FALSE
)
edges_string <- data.frame(
  from = c("AREG", "AREG", "IL22", "IL22", "IL6"),
  to   = c("IL22", "IL6", "REG3G", "IL6", "REG3G"),
  combined_score = c(533, 604, 865, 863, 507),
  stringsAsFactors = FALSE
)
g_string <- graph_from_data_frame(d = edges_string, vertices = nodes_string, directed = FALSE)

node_colors <- c(
  "Gut Barrier" = "#00A087",
  "Inflammation" = "#E64B35",
  "ECM/Fibrosis" = "#F39B7F",
  "Pancreatic" = "#984EA3"
)
set.seed(123)
p_string <- ggraph(g_string, layout = "fr") +

  geom_edge_link(aes(width = combined_score, alpha = combined_score), 
                 color = "#4575b4") +
  geom_node_point(aes(fill = category), shape = 21, size = 12, 
                  color = "grey40", stroke = 0.8) +
  geom_node_text(aes(label = name), size = 4, fontface = "italic", 
                 color = "black", repel = FALSE) +
  geom_edge_link(aes(label = combined_score), 
                 color = NA) +
  geom_node_text(aes(label = ""), size = 0) +
  
  scale_fill_manual(values = node_colors, name = "Function") +
  scale_edge_width_continuous(range = c(0.5, 3), name = "Combined Score") +
  scale_edge_alpha_continuous(range = c(0.3, 0.9), guide = "none") +
  
  labs(
    title = "STRING Protein-Protein Interaction Network",
    subtitle = "",
    fill = "Functional Category"
  ) +
  theme_void() +
  theme(
    plot.title = element_text(face = "bold", size = 15, hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "grey40", hjust = 0.5),
    legend.position = "bottom",
    legend.box = "vertical"
  )

print(p_string)
nwmo_down_genes <- all_protein_diff[["NWMO_vs_NWMH"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% 
  pull(Protein) %>%
  toupper()  

cat(sprintf("NWMO vs NWMH downregulated proteins: %d\n", length(nwmo_down_genes)))

gene_ids <- bitr(nwmo_down_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                 OrgDb = org.Hs.eg.db)
cat(sprintf("Mapped features: %d / %d\n", nrow(gene_ids), length(nwmo_down_genes)))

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

  p_go <- dotplot(go_enrich, showCategory = 15, title = "NWMO vs NWMH: Up-regulated Proteins GO-BP")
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
  
  p_kegg <- dotplot(kegg_enrich, showCategory = 10, title = "NWMO vs NWMH: Down-regulated Proteins KEGG")
  print(p_kegg)
}

write.csv(go_enrich@result, paste0(save_dir, "NWMO_NWMH_Down_GO_Enrichment.csv"), row.names = FALSE)
nwmo_mho_up_genes <- all_protein_diff[["NWMO_vs_MHO"]] %>% 
  filter(significant == TRUE, Log2FC > 0) %>% 
  pull(Protein) %>%
  toupper()  

cat(sprintf("NWMO vs MHO downregulated proteins: %d\n", length(nwmo_mho_up_genes)))

gene_ids <- bitr(nwmo_mho_up_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                 OrgDb = org.Hs.eg.db)
cat(sprintf("Mapped features: %d / %d\n", nrow(gene_ids), length(nwmo_mho_up_genes)))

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

  p_go <- dotplot(go_enrich, showCategory = 15, title = "NWMO vs NWMH: Up-regulated Proteins GO-BP")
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
  
  p_kegg <- dotplot(kegg_enrich, showCategory = 10, title = "NWMO vs NWMH: Down-regulated Proteins KEGG")
  print(p_kegg)
}

write.csv(go_enrich@result, paste0(save_dir, "NWMO_MHO_Up_GO_Enrichment.csv"), row.names = FALSE)
nwmo_muo_up_genes <- all_protein_diff[["NWMO_vs_MUO"]] %>% 
  filter(significant == TRUE, Log2FC > 0) %>% 
  pull(Protein) %>%
  toupper()  

cat(sprintf("NWMO vs MUO upregulated proteins: %d\n", length(nwmo_muo_up_genes)))

gene_ids <- bitr(nwmo_muo_up_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                 OrgDb = org.Hs.eg.db)
cat(sprintf("Mapped features: %d / %d\n", nrow(gene_ids), length(nwmo_muo_up_genes)))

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

  p_go <- dotplot(go_enrich, showCategory = 15, title = "NWMO vs NWMH: Up-regulated Proteins GO-BP")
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
  
  p_kegg <- dotplot(kegg_enrich, showCategory = 10, title = "NWMO vs NWMH: Up-regulated Proteins KEGG")
  print(p_kegg)
}

write.csv(go_enrich@result, paste0(save_dir, "NWMO_MUO_Up_GO_Enrichment.csv"), row.names = FALSE)
nwmo_muo_down_genes <- all_protein_diff[["NWMO_vs_MUO"]] %>% 
  filter(significant == TRUE, Log2FC < 0) %>% 
  pull(Protein) %>%
  toupper()  

cat(sprintf("NWMO vs MUO downregulated proteins: %d\n", length(nwmo_muo_down_genes)))

gene_ids <- bitr(nwmo_muo_down_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                 OrgDb = org.Hs.eg.db)
cat(sprintf("Mapped features: %d / %d\n", nrow(gene_ids), length(nwmo_muo_down_genes)))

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

  p_go <- dotplot(go_enrich, showCategory = 15, title = "NWMO vs NWMH: Up-regulated Proteins GO-BP")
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
  
  p_kegg <- dotplot(kegg_enrich, showCategory = 10, title = "NWMO vs NWMH: Up-regulated Proteins KEGG")
  print(p_kegg)
}

write.csv(go_enrich@result, paste0(save_dir, "NWMO_MUO_Down_GO_Enrichment.csv"), row.names = FALSE)
