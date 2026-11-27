# Additional figure functions. Packages are declared centrally in 00_packages.R.

plot_gwas_panels <- function(gwas_file, output_dir) {
  z <- data.table::fread(gwas_file, check.names = FALSE)
  stopifnot(all(c("#CHROM", "POS", "ID", "P") %in% names(z)))
  if ("TEST" %in% names(z)) z <- z[z$TEST == "ADD", ]
  z$CHR <- suppressWarnings(as.integer(z[["#CHROM"]]))
  z <- z[is.finite(z$P) & z$P > 0 & z$P <= 1 &
           z$CHR %in% 1:22 & is.finite(z$POS), ]
  z <- z[order(z$CHR, z$POS), ]
  chr <- aggregate(POS ~ CHR, data = z, FUN = max)
  chr$offset <- c(0, head(cumsum(as.numeric(chr$POS)), -1))
  z$x <- z$POS + chr$offset[match(z$CHR, chr$CHR)]
  chr$mid <- chr$offset + chr$POS / 2
  p <- ggplot2::ggplot(z, ggplot2::aes(x, -log10(P), colour = factor(CHR %% 2))) +
    ggplot2::geom_point(size = .35, alpha = .7) +
    ggplot2::geom_hline(yintercept = -log10(5e-8), linetype = 2) +
    ggplot2::scale_colour_manual(values = c("#6C91AD", "#C67C87"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = chr$mid, labels = chr$CHR) +
    ggplot2::labs(x = "Chromosome", y = expression(-log[10](P))) +
    ggplot2::theme_classic(base_family = "Times New Roman")
  ggplot2::ggsave(device = grDevices::cairo_pdf, file.path(output_dir, "Figure5A.pdf"), p, width = 10, height = 4.5)
  n <- nrow(z)
  q <- data.frame(Expected = -log10(ppoints(n)), Observed = -log10(sort(z$P)))
  q$Lower <- -log10(stats::qbeta(.975, seq_len(n), n + 1 - seq_len(n)))
  q$Upper <- -log10(stats::qbeta(.025, seq_len(n), n + 1 - seq_len(n)))
  lambda <- median(stats::qchisq(z$P, 1, lower.tail = FALSE)) / stats::qchisq(.5, 1)
  p <- ggplot2::ggplot(q, ggplot2::aes(Expected, Observed)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = Lower, ymax = Upper), fill = "grey90") +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2) +
    ggplot2::geom_point(size = .45, colour = "#6C91AD") +
    ggplot2::labs(x = expression(Expected~-log[10](P)), y = expression(Observed~-log[10](P)),
                  subtitle = sprintf("Genomic inflation factor = %.3f", lambda)) +
    ggplot2::theme_classic(base_family = "Times New Roman")
  ggplot2::ggsave(device = grDevices::cairo_pdf, file.path(output_dir, "Figure5B.pdf"), p, width = 5, height = 5)
  invisible(list(N = n, lambda = lambda))
}

plot_corrected_clean_rocs <- function(roc_file, output_dir) {
  rr <- readRDS(roc_file)
  tasks <- c(B = "Healthy_vs_Unhealthy", C = "MHO_vs_MUO", D = "NWMH_vs_NWMO")
  for (panel in names(tasks)) {
    roc <- rr[[tasks[[panel]]]]
    stopifnot(inherits(roc, "roc"), identical(roc$direction, "<"))
    ci <- as.numeric(pROC::ci.auc(roc, method = "delong"))
    best <- pROC::coords(roc, x = "best", best.method = "youden",
                         ret = c("threshold", "sensitivity", "specificity"), transpose = FALSE)
    d <- data.frame(FPR = 1 - roc$specificities, TPR = roc$sensitivities)
    label <- sprintf("AUC %.3f (95%% CI %.3f-%.3f)", as.numeric(pROC::auc(roc)), ci[1], ci[3])
    p <- ggplot2::ggplot(d, ggplot2::aes(FPR, TPR)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey65") +
      ggplot2::geom_path(colour = "#D37B83", linewidth = .8) +
      ggplot2::geom_point(data = best, ggplot2::aes(1 - specificity, sensitivity),
                          inherit.aes = FALSE, shape = 21, fill = "white", colour = "#855074", size = 2) +
      ggplot2::annotate("text", x = .98, y = .12, label = label, hjust = 1, size = 3) +
      ggplot2::coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::labs(title = gsub("_", " ", tasks[[panel]]), x = "1 - Specificity", y = "Sensitivity") +
      ggplot2::theme_classic(base_family = "Times New Roman")
    ggplot2::ggsave(device = grDevices::cairo_pdf, file.path(output_dir, paste0("SupplementaryFigure9", panel, ".pdf")),
                   p, width = 5.5, height = 5)
    utils::write.csv(best, file.path(output_dir, paste0("SupplementaryFigure9", panel, "_cutoffs.csv")),
                     row.names = FALSE)
  }
}

plot_disease_km_panels <- function(cohort_file, outcome_map_file, output_dir) {
  d <- readRDS(cohort_file)
  d <- d[, nzchar(names(d)), drop = FALSE]
  definitions <- utils::read.csv(outcome_map_file, stringsAsFactors = FALSE)
  d$MDAS_group <- factor(ifelse(d$MDAS_v2_INT > 1, "High",
                                ifelse(d$MDAS_v2_INT < -1, "Low", "Medium")),
                         levels = c("Low", "Medium", "High"))
  order <- c("COPD", "CKD", "Cancer", "T2D", "Stroke", "MI", "Hypertension", "Heart_failure", "Dementia")
  cols <- c("#83B6D5", "#DDB86D", "#D97B7D")
  for (i in seq_along(order)) {
    o <- definitions[definitions$Outcome == order[i], , drop = FALSE]
    stopifnot(nrow(o) == 1, !is.na(o$prevalent))
    a <- d[!is.na(d[[o$prevalent]]) & d[[o$prevalent]] == 0, , drop = FALSE]
    a$.t <- a[[o$time]]; a$.e <- a[[o$event]]
    a <- a[is.finite(a$.t) & a$.t > 0 & !is.na(a$.e) & !is.na(a$MDAS_group), ]
    fit <- survival::survfit(survival::Surv(.t, .e) ~ MDAS_group, data = a)
    logrank <- survival::survdiff(survival::Surv(.t, .e) ~ MDAS_group, data = a)
    pv <- stats::pchisq(logrank$chisq, length(logrank$n) - 1, lower.tail = FALSE)
    grDevices::cairo_pdf(file.path(output_dir, paste0("SupplementaryFigure9", LETTERS[i], ".pdf")),
                         width = 5, height = 5, family = "Times New Roman")
    graphics::plot(fit, fun = "event", col = cols, lwd = 2, conf.int = TRUE,
                    xlim = c(0, 14), xlab = "Follow-up (years)", ylab = "Net disease risk",
                    main = gsub("_", " ", order[i]), mark.time = TRUE)
    graphics::legend("topleft", legend = levels(a$MDAS_group), col = cols, lwd = 2, bty = "n")
    graphics::mtext(if (pv < .0001) "Log-rank P < 0.0001" else sprintf("Log-rank P = %.4f", pv),
                     side = 3, line = .2, family = "Times New Roman")
    grDevices::dev.off()
  }
}

plot_study_design <- function(output_dir) {
  grDevices::cairo_pdf(file.path(output_dir, "SupplementaryFigure1.pdf"), width = 8, height = 8,
                       family = "Times New Roman")
  grid::grid.newpage()
  box <- function(x, y, label, width = .7, height = .09, fill = "#EEF3F7") {
    grid::grid.roundrect(x, y, width, height, r = grid::unit(2, "mm"),
                        gp = grid::gpar(fill = fill, col = "#8CA0AE"))
    grid::grid.text(label, x, y, gp = grid::gpar(fontfamily = "Times New Roman", fontsize = 11))
  }
  arrow <- function(y1, y2) grid::grid.lines(c(.5, .5), c(y1, y2),
                  arrow = grid::arrow(length = grid::unit(2, "mm")))
  box(.5, .9, "UK Biobank analytic population\nn = 495,967")
  box(.5, .72, "Metabolic phenotypes\nNWMH 136,141 | NWMO 26,209\nMHO 195,461 | MUO 138,156", height = .13)
  box(.5, .51, "Clinical, proteomic and metabolomic integration\nMulti-omics cohort: n = 24,919")
  box(.5, .33, "MDAS construction and internal evaluation\nPhenotype discrimination and longitudinal outcomes")
  box(.5, .14, "Genetic associations and related pediatric traits\nGWAS n = 24,858 | BCAMS reported analysis n = 2,833")
  arrow(.855, .79); arrow(.65, .56); arrow(.46, .38); arrow(.28, .19)
  grDevices::dev.off()
}

plot_bcAMS_activity <- function(coefficient_file, interaction_file, output_dir) {
  b <- utils::read.csv(coefficient_file, stringsAsFactors = FALSE)
  s <- utils::read.csv(interaction_file, stringsAsFactors = FALSE)
  stopifnot(all(c("Activity", "B", "SE", "N", "Residual_df") %in% names(b)))
  b$Activity <- factor(b$Activity, levels = c("<3 times/week", ">=3 times/week", "Daily"))
  b <- b[order(b$Activity), ]
  b$Lower <- b$B - stats::qt(.975, b$Residual_df) * b$SE
  b$Upper <- b$B + stats::qt(.975, b$Residual_df) * b$SE
  p <- ggplot2::ggplot(b, ggplot2::aes(Activity, B)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 2, colour = "grey60") +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = Lower, ymax = Upper), width = .12, colour = "#7797AC") +
    ggplot2::geom_point(size = 3, colour = "#C46D7B") +
    ggplot2::labs(x = "Physical activity frequency", y = "rs964184-G coefficient for ln(TG)") +
    ggplot2::theme_classic(base_family = "Times New Roman")
  ggplot2::ggsave(device = grDevices::cairo_pdf, file.path(output_dir, "Figure6G.pdf"), p, width = 6, height = 4.5)
  b$Attenuation_percent <- 100 * (b$B[1] - b$B) / b$B[1]
  p <- ggplot2::ggplot(b[-1, ], ggplot2::aes(Activity, Attenuation_percent)) +
    ggplot2::geom_col(fill = "#7797AC", width = .5) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", Attenuation_percent)), vjust = -.4) +
    ggplot2::labs(x = "Physical activity frequency", y = "Difference in coefficient relative to <3 times/week (%)") +
    ggplot2::theme_classic(base_family = "Times New Roman")
  ggplot2::ggsave(device = grDevices::cairo_pdf, file.path(output_dir, "Figure6H.pdf"), p, width = 6, height = 4.5)
  utils::write.csv(b, file.path(output_dir, "Figure6GH_source_data.csv"), row.names = FALSE)
  utils::write.csv(s, file.path(output_dir, "Interaction_model_source_data.csv"), row.names = FALSE)
  invisible(b)
}

fit_bcAMS_activity_models <- function(d) {
  # Input variables must retain the original coding and preprocessing.
  # SMEAN variables are the saved SPSS series-mean-imputed variables.
  # Their imputation cannot be reconstructed from a restricted analysis subset.
  controls <- c("diet_score", "urban_smean", "sleep_smean", "birthweight_smean",
                "smoke_smean", "alcohol_smean", "BMI", "age", "sex", "rs174548_G")
  stopifnot(all(c("lnTG", "rs964184_G", "activity_stratum", controls) %in% names(d)))
  f <- stats::reformulate(c("rs964184_G", controls), response = "lnTG")
  stratified <- lapply(split(d, d$activity_stratum), function(a) stats::lm(f, data = a))
  controls_interaction <- c("diet_score", "urban", "smoke", "alcohol", "age1", "sex", "puberty", "BMI")
  stopifnot(all(c("exerci_1", controls_interaction) %in% names(d)))
  interaction <- stats::lm(stats::as.formula(paste("lnTG ~ rs964184_G * exerci_1 +",
                              paste(controls_interaction, collapse = " + "))), data = d)
  list(stratified = stratified, interaction = interaction)
}

export_external_annotation <- function(asset_manifest, output_dir) {
  # FUMA and LocusZoom outputs are generated by their respective external tools.
  # This function assembles those original outputs, without re-estimating their statistics.
  m <- utils::read.csv(asset_manifest, stringsAsFactors = FALSE)
  stopifnot(all(c("Panel", "File") %in% names(m)), all(file.exists(m$File)))
  for (i in seq_len(nrow(m))) {
    dest <- file.path(output_dir, paste0("SupplementaryFigure12", m$Panel[i], ".", tools::file_ext(m$File[i])))
    stopifnot(file.copy(m$File[i], dest, overwrite = TRUE))
  }
}
