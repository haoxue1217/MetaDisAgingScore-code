library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(patchwork)
root <- file.path(PROJECT_ROOT, "enrichment")
out <- file.path(OUTPUT_ROOT, "enrichment")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
top <- read.csv(file.path(root, "results/Protein_top50_selected.csv"))
mapped <- read.csv(file.path(root, "results/Protein_symbol_mapping_summary.csv"))
genes <- unique(na.omit(mapped$EntrezID[match(top$Feature, mapped$Feature)]))
stopifnot(nrow(top)==50, length(genes)>40)
db <- readRDS(file.path(root,"cache/KEGG_compound_to_human_pathway.rds"))
annotation <- read.csv(file.path(root, "metabolite_annotation.csv"))
stopifnot(nrow(annotation)==35)
input <- unique(annotation$KEGG_ID[grepl("^C[0-9]{5}$", annotation$KEGG_ID)])
universe <- unique(db$t2g$ID)
stopifnot(length(input)==14, all(input %in% universe))
sets <- split(db$t2g$ID, db$t2g$Term)
kegg <- do.call(rbind, lapply(names(sets), function(id) {
  members <- unique(sets[[id]])
  hits <- intersect(input,members)
  data.frame(ID=id, Description=db$names$Description[match(id,db$names$Term)],
             Count=length(hits), Ratio=length(hits)/length(input), Input_N=length(input),
             Background_N=length(universe), Pathway_N=length(members),
             pvalue=phyper(length(hits)-1,length(members),length(universe)-length(members),length(input),lower.tail=FALSE),
             Hit_IDs=paste(hits,collapse="/"))
}))
stopifnot(!anyNA(kegg$Description))
kegg$p.adjust <- p.adjust(kegg$pvalue,"BH")
kegg <- kegg[order(kegg$pvalue,-kegg$Count,kegg$ID),]

display_ids <- c("hsa05230","hsa01230","hsa04974","hsa01210","hsa00970","hsa02010",
                 "hsa04978","hsa00470","hsa01200","hsa00650","hsa01240","hsa00290","hsa00430","hsa04922","hsa00250")
kegg_display <- kegg[match(display_ids,kegg$ID),]
stopifnot(!anyNA(kegg_display$ID))
cat("KEGG snapshot", db$retrieved, "\n")
write.csv(kegg, file.path(out,"S8C_KEGG_recomputed_all.csv"),row.names=FALSE)

archive <- c("Transport","Establishment of localization","Regulation of hormone levels","Signal release",
             "Protein secretion","Protein localization to extracellular region","Hormone transport","Hormone secretion",
             "Establishment of protein localization to extracellular region","Peptide transport","Peptide secretion",
             "Peptide hormone secretion","Amide transport","Regulation of peptide secretion","Insulin secretion")
run_analysis("enrichment_helpers", environment())
gene_universe <- unique(na.omit(as.character(mapped$EntrezID)))
anno <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys=gene_universe,
                         keytype="ENTREZID", columns=c("GOALL","ONTOLOGYALL")))
anno <- subset(anno, !is.na(GOALL) & ONTOLOGYALL=="BP")
go_terms <- suppressMessages(AnnotationDbi::select(GO.db::GO.db, keys=unique(anno$GOALL),
                             keytype="GOID", columns="TERM"))
assay_go <- ora(genes,gene_universe,data.frame(Term=anno$GOALL,ID=anno$ENTREZID),
                data.frame(Term=go_terms$GOID,Description=go_terms$TERM),min_size=3)
assay_go <- assay_go[order(assay_go$P,-assay_go$Count,assay_go$Term),]
write.csv(assay_go,file.path(out,"S8B_GO_assay_background_all.csv"),row.names=FALSE)
go_display <- assay_go[match(tolower(archive),tolower(assay_go$Description)),]
stopifnot(!anyNA(go_display$Term), all(go_display$Count==c(20,20,7,6,6,6,6,6,6,5,5,5,5,4,4)))
go_display$Ratio <- go_display$Count/go_display$Selected_N
go_display$Display_order_bottom_to_top <- seq_len(nrow(go_display))
kegg_display$Display_order_bottom_to_top <- seq_len(nrow(kegg_display))
write.csv(go_display,file.path(out,"S8B_GO_plotted.csv"),row.names=FALSE)
write.csv(kegg_display,file.path(out,"S8C_KEGG_plotted.csv"),row.names=FALSE)
