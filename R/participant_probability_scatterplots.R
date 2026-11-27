Sys.setlocale("LC_ALL", "English_United States.utf8")

root <- PROJECT_ROOT
input <- file.path(root, "omics_validation/native_missing/first_split.rds")
out <- file.path(root, "phenotype_probabilities")
dir.create(out, showWarnings = FALSE)
z <- readRDS(input)
stopifnot(!anyDuplicated(z$test_eid), !any(z$test_eid %in% z$train_eid))
models <- c("Metabolic", "Protein", "Full")
model_labels <- c("Metabolomic-only", "Proteomic-only", "Full multi-omics")
classes <- c("NWMH", "MHO", "NWMO", "MUO")
dat <- do.call(rbind, lapply(models, function(m) {
  p <- z$probabilities[[m]]
  stopifnot(nrow(p) == length(z$test_eid), all(classes %in% colnames(p)),
            max(abs(rowSums(p) - 1)) < 1e-5, all(is.finite(p)), all(p >= 0 & p <= 1))
  data.frame(eid = z$test_eid, Model = m, Phenotype = as.character(z$test_labels),
               BMI_probability = p[, "MHO"] + p[, "MUO"],
               Unhealthy_probability = p[, "NWMO"] + p[, "MUO"])
}))
stopifnot(nrow(dat) == 3L * 7474L, all(table(dat$Model) == 7474L))
dat$Model <- factor(dat$Model, levels = models, labels = model_labels)
dat$Phenotype <- factor(dat$Phenotype, levels = classes)
saveRDS(dat, file.path(out, "Participant_probabilities.rds"))
# Reorder drawing only; every observation is retained and no coordinates are jittered.
set.seed(20261110L)
draw_order <- sample(seq_len(7474L))
dat <- do.call(rbind, lapply(model_labels, function(m) dat[dat$Model == m, ][draw_order, ]))
pal <- c(NWMH = "#6C98BB", MHO = "#CFAD56", NWMO = "#4C9C90", MUO = "#C76B76")
shapes <- c(NWMH = 21, MHO = 22, NWMO = 24, MUO = 23)
centres <- function(d) {
  aggregate(d[, c("BMI_probability", "Unhealthy_probability")],
            d[, c("Model", "Phenotype")], median)
}
base_theme <- theme_classic(base_family = "Times New Roman", base_size = 8) +
  theme(strip.background = element_blank(), strip.text = element_text(size = 10, face = "bold"),
        axis.line = element_line(linewidth = .35), axis.ticks = element_line(linewidth = .3),
        axis.title = element_text(size = 9), axis.text = element_text(size = 8),
        legend.position = "bottom", legend.title = element_blank(),
        legend.text = element_text(size = 8), legend.key.width = grid::unit(11, "mm"),
        plot.title = element_text(size = 12, face = "bold"),
        plot.subtitle = element_text(size = 9, colour = "#444444"),
        plot.caption = element_text(size = 7.5, hjust = 0),
        panel.spacing = grid::unit(5, "mm"), plot.margin = margin(8, 8, 8, 8))
make_scatter <- function(d, title, subtitle, reference = FALSE) {
  p <- ggplot(d, aes(BMI_probability, Unhealthy_probability)) +
    geom_point(aes(colour = Phenotype), alpha = .20, size = .37, shape = 16, stroke = 0,
                 show.legend = FALSE) +
    geom_point(data = centres(d), aes(fill = Phenotype, shape = Phenotype), size = 2.45,
                 stroke = .45, colour = "#252525") +
    scale_colour_manual(values = pal, drop = TRUE) +
    scale_fill_manual(values = pal, drop = TRUE) +
    scale_shape_manual(values = shapes, drop = TRUE) +
    scale_x_continuous(breaks = c(0, .5, 1), labels = c("0", "0.5", "1.0"), expand = expansion(mult = .025)) +
    scale_y_continuous(breaks = c(0, .5, 1), labels = c("0", "0.5", "1.0"), expand = expansion(mult = .025)) +
    coord_fixed(ratio = 1, xlim = c(0, 1), ylim = c(0, 1)) +
    facet_wrap(~Model, nrow = 1) + base_theme +
    labs(x = "Classifier probability of overweight/obesity",
           y = "Classifier probability of\nmetabolic unhealthiness", title = title, subtitle = subtitle,
           caption = "Small points: participants; outlined symbols: phenotype medians.\nThese classifier outputs are not calibrated population risks.")
  if (reference) p <- p +
    geom_vline(xintercept = .5, linewidth = .3, linetype = "dashed", colour = "#8E989F") +
    geom_hline(yintercept = .5, linewidth = .3, linetype = "dashed", colour = "#8E989F")
  p
}
export <- function(p, name, width = 7.2, height = 3.65) {
  stopifnot(capabilities("cairo"))
  cairo_pdf(file.path(out, paste0(name, ".pdf")), width = width, height = height, family = "Times New Roman", bg = "white")
  tryCatch(print(p), finally = dev.off())
  svglite::svglite(file.path(out, paste0(name, ".svg")), width = width, height = height, bg = "white")
  tryCatch(print(p), finally = dev.off())
  ragg::agg_png(file.path(out, paste0(name, ".png")), width = width, height = height, units = "in", res = 450, background = "white")
  tryCatch(print(p), finally = dev.off())
}
main <- make_scatter(dat, "Complementary phenotype discrimination",
                     "Same 7,474 held-out participants; fixed split selected before inspection")
export(main, "Participant_scatter_three_models")
# Focused views use scientifically defined strata, not visually selected participants.
normal <- dat[dat$Phenotype %in% c("NWMH", "NWMO"), ]
healthy <- dat[dat$Phenotype %in% c("NWMH", "MHO"), ]
export(make_scatter(normal, "Metabolic health within normal weight",
                    "NWMH vs NWMO; the same 2,378 participants in each panel"), "Normal_weight_participant_scatter")
export(make_scatter(healthy, "BMI category within metabolic health",
                    "NWMH vs MHO; the same 4,660 participants in each panel"), "Metabolically_healthy_participant_scatter")
# Marginal probability AUCs differ from the symmetric pairwise Hand-Till values.
au <- function(y, s) as.numeric(auc(roc(y, s, levels = c(0, 1), direction = "<", quiet = TRUE)))
metrics <- do.call(rbind, lapply(model_labels, function(m) {
  a <- dat[dat$Model == m, ]; nw <- a[a$Phenotype %in% c("NWMH", "NWMO"), ]
  mh <- a[a$Phenotype %in% c("NWMH", "MHO"), ]
  data.frame(Model = m, Test_N = nrow(a),
               Normal_weight_metabolic_AUC = au(as.integer(nw$Phenotype == "NWMO"), nw$Unhealthy_probability),
               Healthy_BMI_category_AUC = au(as.integer(mh$Phenotype == "MHO"), mh$BMI_probability))
}))
write.csv(metrics, file.path(out, "Marginal_probability_discrimination.csv"), row.names = FALSE)
write.csv(centres(dat), file.path(out, "Phenotype_median_coordinates.csv"), row.names = FALSE)
count <- as.data.frame(table(dat$Model, dat$Phenotype)); names(count) <- c("Model", "Phenotype", "N")
write.csv(count, file.path(out, "Displayed_participant_counts.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
cat("PARTICIPANT_SCATTER_COMPLETE\n");print(metrics)
