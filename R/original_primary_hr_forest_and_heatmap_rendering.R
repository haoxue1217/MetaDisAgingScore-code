z <- read.csv(file.path(analysis_folder("survival_associations"), "Primary_demographic_HR_corrected_GROUPED_ETHNICITY.csv"))
z <- z[z$Score == "MDAS_v2_INT", ]
z <- z[order(z$HR, decreasing = TRUE), ]
z$Outcome <- factor(z$Outcome, levels = rev(z$Outcome))
p <- ggplot2::ggplot(z, ggplot2::aes(HR, Outcome)) +
  ggplot2::geom_vline(xintercept = 1, linetype = 2, colour = "grey65") +
  ggplot2::geom_segment(ggplot2::aes(x = Lower, xend = Upper, yend = Outcome), linewidth = .65) +
  ggplot2::geom_point(ggplot2::aes(colour = HR), size = 3) +
  ggplot2::scale_x_log10() + ggplot2::theme_classic(base_family = "Times New Roman") +
  ggplot2::labs(x = "Adjusted hazard ratio (95% CI)", y = NULL)
ggplot2::ggsave(device = grDevices::cairo_pdf, file.path(OUTPUT_ROOT, "Figure4E.pdf"), p, width = 7, height = 5)
