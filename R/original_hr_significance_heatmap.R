z <- read.csv(file.path(analysis_folder("survival_associations"), "Primary_demographic_HR_corrected_GROUPED_ETHNICITY.csv"))
z <- z[z$Score == "MDAS_v2_INT", ]
z <- z[order(z$HR, decreasing = TRUE), ]
z$Outcome <- factor(z$Outcome, levels = rev(z$Outcome))
p <- ggplot2::ggplot(z, ggplot2::aes(Outcome, HR, fill = -log10(pmax(P, 1e-300)))) +
  ggplot2::geom_col() + ggplot2::coord_flip() +
  ggplot2::labs(x = NULL, y = "Adjusted hazard ratio", fill = "-log10(P)") +
  ggplot2::theme_classic(base_family = "Times New Roman")
ggplot2::ggsave(device = grDevices::cairo_pdf, file.path(OUTPUT_ROOT, "Figure4F.pdf"), p, width = 7, height = 5)
