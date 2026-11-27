# Figure 6D-F. Run with Rscript; requires ggplot2 and Cairo graphics.
# Optional first argument: figure output directory.
library(ggplot2)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else OUTPUT_ROOT
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Archived correlation coefficients and P values for the displayed traits.
raw <- read.csv(text = paste(c(
  "\"Variable\",\"rs174548_corr\",\"rs174548_p\",\"rs964184_corr\",\"rs964184_p\"",
  "\"Metabolic Phenotype\",-0.012,0.508,-0.005,0.771",
  "\"Tanner stage\",-0.04,0.027,0.02,0.26",
  "\"Fat-mass %\",-0.036,0.048,-0.007,0.697",
  "\"BMR\",-0.064,0.000362,-0.027,0.13",
  "\"BMI\",-0.049,0.006,-0.033,0.066",
  "\"Waist\",-0.055,0.002,-0.028,0.121",
  "\"SBP\",-0.032,0.074,-0.017,0.35",
  "\"DBP\",-0.028,0.121,-0.03,0.088",
  "\"lnTC\",-0.043,0.016,0.036,0.041",
  "\"lnLDL\",-0.051,0.004,0.042,0.018",
  "\"lnHDL\",-0.014,0.444,-0.034,0.054",
  "\"lntg\",0.017,0.347,0.109,1e-09",
  "\"FPG\",-0.091,2.99e-07,0.007,0.703",
  "\"lnINS0\",-0.037,0.039,-0.043,0.016",
  "\"Leptin\",-0.037,0.038,-0.026,0.153",
  "\"Adiponectin\",0.002,0.896,-0.036,0.045"
), collapse = "\n"))
stopifnot(nrow(raw) == 16L, !anyDuplicated(raw$Variable))
write.csv(raw, file.path(out, 'Figure6_DEF_adipokines_source_data.csv'), row.names = FALSE)

lipids <- c('lnTC', 'lnLDL', 'lnHDL', 'lntg', 'FPG', 'lnINS0')
anthro <- c('BMI', 'Waist', 'Fat-mass %', 'BMR', 'SBP', 'DBP')
adipokines <- c('Leptin', 'Adiponectin')
traits <- c(adipokines, lipids, anthro)
family <- 'Times New Roman'
long <- do.call(rbind, lapply(c('rs174548', 'rs964184'), function(snp) {
  data.frame(Variable = raw$Variable, SNP = paste0(snp, '-G'),
             r = raw[[paste0(snp, '_corr')]], p = raw[[paste0(snp, '_p')]])
}))
long$logp <- -log10(long$p)
stopifnot(all(is.finite(long$logp)), all(long$p > 0 & long$p <= 1))

common <- theme_minimal(base_family = family, base_size = 11) +
  theme(panel.grid.minor = element_blank(), axis.text = element_text(colour = 'black'),
        plot.title = element_text(face = 'bold', hjust = .5, size = 12),
        plot.tag = element_text(face = 'bold', size = 12),
        legend.key.height = grid::unit(.3, 'cm'), legend.key.width = grid::unit(.3, 'cm'),
        legend.title = element_text(size = 9), legend.text = element_text(size = 8),
        legend.box.spacing = grid::unit(2, 'pt'), legend.spacing.y = grid::unit(5, 'pt'),
        plot.margin = margin(7, 4, 6, 4))
legend_size <- expression(-log[10](italic(P)))
size_guide <- guide_legend(order = 1, override.aes = list(colour = 'black', alpha = 1))
color_guide <- guide_colourbar(order = 2, barheight = grid::unit(1.7, 'cm'))

df <- subset(long, Variable %in% traits)
df$Group <- factor(ifelse(df$Variable %in% adipokines, 'Adipokines',
                          ifelse(df$Variable %in% lipids, 'Lipids/Glucose', 'Anthropometric')),
                   levels = c('Adipokines', 'Lipids/Glucose', 'Anthropometric'))
df$Variable <- factor(df$Variable, levels = rev(traits))
heatmap <- ggplot(df, aes(SNP, Variable)) +
  geom_point(aes(colour = r, size = logp), alpha = .85) +
  facet_grid(Group ~ ., scales = 'free_y', space = 'free_y') +
  scale_colour_gradient2(low = '#2166AC', mid = '#F7F7F7', high = '#B2182B',
                         limits = c(-.12, .12), breaks = c(-.1, 0, .1)) +
  scale_size_continuous(range = c(1.2, 7), breaks = c(2, 5, 8), limits = c(0,9)) +
  guides(size = size_guide, colour = color_guide) +
  labs(tag = '(D)', title = 'Bubble Heatmap', x = NULL, y = NULL,
       colour = 'Correlation (r)', size = legend_size) + common +
  theme(panel.border = element_rect(colour = 'grey85', fill = NA),
        panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(linetype = 'dotted'),
        strip.text.y = element_text(angle = 0, face = 'bold', size = 8),
        axis.text.x = element_text(angle = 41, hjust = 1, face = 'bold', size = 9),
        axis.text.y = element_text(face = 'bold', size = 9))
volcano <- function(snp, tag, low, high, xlim, ylim, lim_r, positions,
                    threshold = 1e-6, threshold_label = 'P = 1e-6') {
  d <- subset(long, SNP == paste0(snp, '-G'))
  d$Label <- d$Variable
  d$Label[d$Variable == 'lntg'] <- 'TG'
  d$xlab <- positions[d$Variable, 1]
  d$ylab <- positions[d$Variable, 2]
  stopifnot(all(is.finite(d$xlab)), all(is.finite(d$ylab)))
  ggplot(d, aes(r, logp)) +
    geom_hline(yintercept = -log10(.05), colour = 'grey55', linetype = 'dashed', linewidth = .35) +
    geom_hline(yintercept = -log10(threshold), colour = '#CC4C4C', linetype = 'dashed', linewidth = .45) +
    geom_vline(xintercept = 0, colour = 'grey77', linewidth = .35) +
    geom_segment(aes(xend = xlab, yend = ylab), colour = 'grey72', linewidth = .25) +
    geom_point(aes(size = logp, colour = r), alpha = .9) +
    geom_text(aes(xlab, ylab, label = Label), family = family, fontface = 'bold', size = 2.8) +
    annotate('text', x = xlim[2]-.004, y = -log10(threshold) + .28, label = threshold_label,
             hjust = 1, family = family, fontface = 'italic', colour = '#CC4C4C', size = 2.9) +
    scale_colour_gradient2(low = low, mid = 'grey88', high = high,
                           limits = c(-lim_r, lim_r)) +
    scale_size_continuous(range = c(1.2, 6), limits = c(0,9), breaks = c(2, 5, 8)) +
    guides(size = size_guide, colour = color_guide) +
    coord_cartesian(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(tag = tag, title = paste('Volcano Plot:', snp), x = 'Correlation coefficient (r)',
         y = expression(-log[10](italic(P))), colour = 'Correlation (r)', size = legend_size) + common
}

pos <- function(x, y) matrix(c(x,y), ncol = 2, dimnames = list(raw$Variable, NULL))
e <- volcano('rs174548', '(E)', '#2166AC', '#B2182B', c(-.112,.052), c(0,7.15), .11,
             pos(c(.013,-.074,-.08,-.062,-.027,-.072,-.018,-.018,-.019,-.071,-.012,.034,-.072,-.014,.019,.026),
                 c(.43,1.66,.68,3.72,2.59,2.91,1.01,.72,1.90,2.46,.21,.66,6.78,1.43,1.75,.18)))
f <- volcano('rs964184', '(F)', '#1B7837', '#FEE08B', c(-.091,.129), c(0,9.65), .11,
             pos(c(-.038,.049,-.041,-.062,-.061,-.055,.022,-.067,.061,.067,-.060,.109,.041,-.065,.018,-.046),
                 c(.15,.83,.53,1.00,2.45,1.98,.60,.75,1.56,1.91,1.44,9.22,.28,2.97,1.10,3.40)),
             threshold = 5e-8, threshold_label = 'P = 5e-8')
draw <- function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, 3,
    widths = grid::unit(c(.93,1.05,1.05), 'null'))))
  plots <- list(heatmap, e, f)
  for (i in seq_along(plots))
    print(plots[[i]], newpage = FALSE, vp = grid::viewport(layout.pos.col = i))
  grid::popViewport()
  invisible(grDevices::dev.off())
}
export <- function(ext) file.path(out, paste0('Figure6_DEF_adipokines.', ext))
grDevices::cairo_pdf(export('pdf'), width = 11.8, height = 5.25, family = family)
draw()
grDevices::png(export('png'), width = 11.8, height = 5.25, units = 'in', res = 300, type = 'cairo')
draw()
grDevices::tiff(export('tiff'), width = 11.8, height = 5.25, units = 'in', res = 600,
                type = 'cairo', compression = 'lzw')
draw()
