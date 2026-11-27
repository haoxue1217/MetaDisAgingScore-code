library(ggplot2)
library(patchwork)
work <- OUTPUT_ROOT
read_table <- function(name) read.csv(file.path(work,paste0(name,".csv")))
wrap <- function(labels) vapply(labels,function(x) paste(strwrap(x,36),collapse="\n"),"")
base <- manuscript_theme(style="boxed") +
  theme(panel.grid.minor=element_blank(), plot.title=element_text(face="bold"),
        plot.subtitle=element_text(size=9), plot.tag=element_text(face="bold"))
export <- function(plot,name,w,h) {
  ggsave(file.path(OUTPUT_ROOT,paste0(name,".pdf")),plot,width=w,height=h,device=cairo_pdf)
  ggsave(file.path(work,paste0(name,"_QA.png")),plot,width=w,height=h,dpi=110,bg="white")
}
pls_palette <- PLS_COLOURS
for (panel in c("S5B","S6B")) {
  bins <- read_table(paste0(panel,"_PLS_bins"))
  centers <- read_table(paste0(panel,"_PLS_group"))
  v <- read_table(paste0(panel,"_PLS_variance"))$Percent_X_variance
  stopifnot(all(bins$N>=10))
  p <- ggplot(bins,aes(xmin=Component_1_bin_lower,xmax=Component_1_bin_upper,
                       ymin=Component_2_bin_lower,ymax=Component_2_bin_upper,fill=N)) +
    geom_rect() +
    geom_point(data=centers,aes(Component_1_mean,Component_2_mean),inherit.aes=FALSE,shape=4,stroke=.7) +
    facet_wrap(~Phenotype,nrow=2) +
    scale_fill_gradientn(colours=pls_palette, trans="log10") +
    coord_fixed() + labs(x=sprintf("Component 1 (%.1f%%)",v[1]),y=sprintf("Component 2 (%.1f%%)",v[2]),
                         title=if(panel=="S5B") "Metabolic Aging Score cohort" else "Metabolic Health Score cohort",
                         subtitle="PLS-DA scores grouped in 1 × 1 bins with at least 10 participants",
                         fill="Participants per bin",tag="(B)") + base
  export(p,paste0("Supplementary Figure ",substring(panel,2)," - aggregated PLS-DA light blue"),7,6)
}
