library(ggplot2)
library(patchwork)

work <- file.path(OUTPUT_ROOT, "enrichment")
plot_enrichment <- function(data, p_column, title, subtitle, x_title, tag, hue, breaks) {
  lines <- lapply(data$Description, strwrap, width=36)
  labels <- vapply(lines, paste, "", collapse="\n")
  line_count <- lengths(lines)
  data$Position <- c(0, cumsum(.48 + .42 * (head(line_count,-1) + tail(line_count,-1))))
  stopifnot(all(data[[p_column]] > 0), all(data$Ratio > 0), nrow(data) == 15)
  data$LogP <- -log10(data[[p_column]])
  palette <- colorspace::sequential_hcl(9, h=hue, c=c(51,20), l=c(42,83), rev=TRUE)
  ggplot(data, aes(Ratio, Position)) +
    geom_point(aes(size=Count, fill=LogP), shape=21, colour="#48454A", stroke=.17) +
    scale_fill_gradientn(colours=palette, name=expression(-log[10](italic(P))),
                         guide=guide_colourbar(order=1, barwidth=unit(4,"pt"), barheight=unit(33,"pt"))) +
    scale_size_area(max_size=3.9, breaks=breaks, name="Hits",
                    guide=guide_legend(order=2, override.aes=list(fill="#ADB5BD"))) +
    scale_x_continuous(breaks=scales::breaks_pretty(n=4), expand=expansion(mult=c(.09,.1))) +
    scale_y_continuous(breaks=data$Position, labels=labels, expand=expansion(add=.8)) +
    labs(title=title, subtitle=subtitle, x=x_title, y=NULL, tag=tag) +
    manuscript_theme(6.6, style="boxed") +
    theme(panel.grid.minor=element_blank(),
          panel.grid.major=element_line(linewidth=.25, colour="#EDEEF0"),
          panel.border=element_rect(linewidth=.32),
          axis.text.y=element_text(size=5.8, lineheight=.84, colour="#24272B"),
          axis.text.x=element_text(colour="#24272B"),
          axis.ticks.length=unit(1.3,"pt"),
          plot.title=element_text(face="bold", size=8.2),
          plot.subtitle=element_text(size=6, lineheight=.96, margin=margin(b=3)),
          plot.title.position="plot", plot.tag=element_text(size=9, face="bold"),
          plot.margin=margin(3,3,3,3),
          legend.key.height=unit(7,"pt"), legend.key.width=unit(8,"pt"),
          legend.spacing.y=unit(2,"pt"), legend.box.spacing=unit(2,"pt"),
          legend.title=element_text(size=6.2), legend.text=element_text(size=5.6))
}

go <- read.csv(file.path(work,"S8B_GO_plotted.csv"))
kegg <- read.csv(file.path(work,"S8C_KEGG_plotted.csv"))
for (version in c("supplementary","response")) {
  tags <- if(version=="supplementary") c("(B)","(C)") else c("(C)","(D)")
  b <- plot_enrichment(go,"P","Top 50 MDAS proteins",
                       "GO biological process\nNo terms passed BH FDR < 0.05","Gene ratio",tags[1],248,c(4,8,12,16,20))
  c <- plot_enrichment(kegg,"pvalue","MDAS metabolomic features",
                       "KEGG pathways\n14 mapped compounds from 35 features","Compound ratio",tags[2],24,c(3,5,7,9))
  pair <- b+c
  ggsave(file.path(work,paste0("enrichment_",version,".pdf")),pair,width=6.8,height=3.1,device=cairo_pdf)
}
