base_dir <- file.path(PROJECT_ROOT, "enrichment")
run_analysis("enrichment_configuration", environment())
run_analysis("enrichment_helpers", environment())
need_packages("ggplot2")
f <- load_feature_tables(); ann <- read_annotations()
pf <- choose_top(f, "Proteomic", cfg$network_protein_top)
mf <- choose_top(f, "Metabolomic", cfg$network_metabolite_top)
if (exists(cfg$observed_object, envir = .GlobalEnv, inherits = FALSE)) {
  d <- get(cfg$observed_object, envir = .GlobalEnv)
  data_status <- "Provided observed-value matrix; no additional imputation"
} else {
  d <- readRDS(cfg$imputed_file)
  data_status <- "Previously imputed matrix; exploratory network, observed-value sensitivity still required"
  warning(data_status)
}
d <- as.data.frame(d)
if (!all(c("eid", pf, mf) %in% names(d))) stop("Data must include eid and every selected feature.")
if (anyNA(d$eid) || anyDuplicated(d$eid)) stop("Missing or duplicated participant IDs.")
cohort <- readRDS(cfg$cohort_file)
stopifnot(!anyDuplicated(cohort$eid), all(c("Age", "Sex", "category") %in% names(cohort)))
before <- nrow(d); d <- d[d$eid %in% cohort$eid, c("eid", pf, mf), drop = FALSE]
i <- match(d$eid, cohort$eid)
d$Age <- cohort$Age[i]; d$Sex <- cohort$Sex[i]; d$category <- as.character(cohort$category[i])
if (anyNA(d$category) || any(!d$category %in% c("NWMH", "MHO", "NWMO", "MUO"))) stop("Invalid phenotype labels.")
if (!all(vapply(d[, c(pf, mf), drop = FALSE], is.numeric, logical(1)))) stop("Omics columns must be numeric; no implicit factor conversion.")
write_table(data.frame(Input_N = before, Matched_MDAS_cohort_N = nrow(d), Outside_cohort_excluded = before - nrow(d),
                        Matrix = data_status), "Network_sample_summary.csv")
write_table(f[match(c(pf, mf), f$Feature), ], "Network_selected_features.csv")
# Conditional rank correlation: Pearson correlation of residualized ranks.
# This is partial rank correlation, not a causal/independent-contribution estimate.
pair_stat <- function(x, y, cv, type) {
  ok <- is.finite(x) & is.finite(y)
  if (type != "Spearman") {
    ok <- ok & is.finite(cv$Age) & !is.na(cv$Sex)
    if (type == "Rank_adjusted_age_sex_phenotype") ok <- ok & !is.na(cv$category)
  }
  x <- x[ok]; y <- y[ok]; n <- length(x)
  blank <- function(reason) data.frame(N = n, Rho = NA_real_, P = NA_real_, DF = NA_real_, Status = reason)
  if (n < cfg$min_pair_n) return(blank("Too few complete pairs"))
  if (sd(x) == 0 || sd(y) == 0) return(blank("Constant feature"))
  if (type == "Spearman") {
    z <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
    return(data.frame(N = n, Rho = unname(z$estimate), P = z$p.value, DF = n - 2L, Status = "OK"))
  }
  a <- cv[ok, , drop = FALSE]
  a$Age_rank <- rank(a$Age, ties.method = "average")
  a$Sex <- droplevels(factor(a$Sex)); a$category <- droplevels(factor(a$category))
  terms <- c("Age_rank", if (nlevels(a$Sex) > 1L) "Sex",
             if (type == "Rank_adjusted_age_sex_phenotype" && nlevels(a$category) > 1L) "category")
  Z <- model.matrix(reformulate(terms), data = a); q <- qr(Z)
  rx <- qr.resid(q, rank(x, ties.method = "average")); ry <- qr.resid(q, rank(y, ties.method = "average"))
  if (sd(rx) < 1e-10 || sd(ry) < 1e-10) return(blank("No residual variation"))
  rho <- max(-1, min(1, cor(rx, ry))); df <- n - q$rank - 1L
  if (df < 1L) return(blank("Insufficient residual degrees of freedom"))
  t <- abs(rho) * sqrt(df / pmax(1 - rho^2, .Machine$double.eps))
  data.frame(N = n, Rho = rho, P = 2 * pt(-t, df = df), DF = df, Status = "OK")
}
analyse_pairs <- function(a, group, type) {
  pairs <- expand.grid(Protein = pf, Metabolite = mf, stringsAsFactors = FALSE)
  vals <- lapply(seq_len(nrow(pairs)), function(j) pair_stat(a[[pairs$Protein[j]]], a[[pairs$Metabolite[j]]], a, type))
  r <- cbind(pairs, do.call(rbind, vals)); r$Group <- group; r$Analysis <- type
  valid <- is.finite(r$P); r$FDR <- NA_real_
  r$FDR[valid] <- p.adjust(r$P[valid], method = "BH")
  r$Retained <- !is.na(r$FDR) & r$FDR < cfg$fdr_cutoff & abs(r$Rho) > cfg$rho_cutoff
  r
}
ans <- list()
for (type in c("Spearman", "Rank_adjusted_age_sex", "Rank_adjusted_age_sex_phenotype")) {
  message("Cross-omics correlations: pooled ", type)
  ans[[type]] <- analyse_pairs(d, "All", type)
}
if (cfg$within_phenotype) for (g in c("NWMH", "MHO", "NWMO", "MUO")) {
  message("Cross-omics correlations: ", g)
  ans[[g]] <- analyse_pairs(d[d$category == g, , drop = FALSE], g, "Spearman")
}
all <- do.call(rbind, ans); all$FDR_all_analyses <- NA_real_
valid <- is.finite(all$P); all$FDR_all_analyses[valid] <- p.adjust(all$P[valid], method = "BH")
write_table(all, "Cross_omics_all_pairs_all_analyses.csv")
write_table(all[all$Retained, ], "Cross_omics_edges_FDR_and_effect_threshold.csv")
summary <- do.call(rbind, lapply(split(all, interaction(all$Group, all$Analysis, drop = TRUE)), function(a) {
  data.frame(Group = a$Group[1], Analysis = a$Analysis[1], Pairs_planned = nrow(a), Pairs_testable = sum(a$Status == "OK"),
             Retained_edges = sum(a$Retained), Positive_edges = sum(a$Retained & a$Rho > 0, na.rm = TRUE),
             Negative_edges = sum(a$Retained & a$Rho < 0, na.rm = TRUE), Matrix = data_status)
}))
write_table(summary, "Network_summary.csv")
label <- function(v) {
  a <- ann$Label[match(v, ann$Feature)]; a[is.na(a)] <- toupper(v[is.na(a)]); a
}
network_plot <- function(a, title) {
  e <- a[a$Retained, ]

  np <- length(pf)
  nm <- length(mf)

  theta_p <- seq(0, 2 * pi, length.out = np + 1)[-(np + 1)]
  theta_m <- seq(0, 2 * pi, length.out = nm + 1)[-(nm + 1)]

  r_p <- 1.0
  r_m <- 2.8

  nodes_p <- data.frame(
    Feature = pf,
    Block = "Protein",
    x = r_p * cos(theta_p),
    y = r_p * sin(theta_p),
    angle = theta_p * 180 / pi,
    is_left = cos(theta_p) < 0
  )
  
  nodes_m <- data.frame(
    Feature = mf,
    Block = "Metabolite",
    x = r_m * cos(theta_m),
    y = r_m * sin(theta_m),
    angle = theta_m * 180 / pi,
    is_left = cos(theta_m) < 0
  )
  
  nodes <- rbind(nodes_p, nodes_m)

  nodes$text_angle <- ifelse(nodes$is_left, nodes$angle + 180, nodes$angle)
  nodes$hjust <- ifelse(nodes$is_left, 1, 0)

  text_pad <- 0.18
  nodes$tx <- nodes$x + cos(nodes$angle * pi / 180) * text_pad
  nodes$ty <- nodes$y + sin(nodes$angle * pi / 180) * text_pad
  
  nodes$Label <- vapply(label(nodes$Feature), function(v) paste(strwrap(v, 24), collapse = "\n"), "")

  degree <- table(c(e$Protein, e$Metabolite))
  nodes$Degree <- as.numeric(degree[nodes$Feature])
  nodes$Degree[is.na(nodes$Degree)] <- 0

  if (nrow(e)) {
    e$x <- nodes$x[match(e$Protein, nodes$Feature)]
    e$y <- nodes$y[match(e$Protein, nodes$Feature)]
    e$xend <- nodes$x[match(e$Metabolite, nodes$Feature)]
    e$yend <- nodes$y[match(e$Metabolite, nodes$Feature)]
  } else {
    e <- data.frame(x = numeric(), xend = numeric(), y = numeric(), yend = numeric(), Rho = numeric())
  }

  p <- ggplot2::ggplot() +

    ggplot2::geom_segment(data = e, ggplot2::aes(x = x, y = y, xend = xend, yend = yend, colour = Rho, linewidth = abs(Rho)), alpha = .55) +
    ggplot2::scale_colour_gradient2(low = "#537FA3", mid = "#E7E7E7", high = "#BF6475", midpoint = 0, limits = c(-1, 1)) +
    ggplot2::scale_linewidth_continuous(range = c(.25, 1.15), guide = "none") +

    ggplot2::geom_point(data = nodes, ggplot2::aes(x, y, shape = Block, fill = Block), size = 2.8, colour = "#333333", stroke = .35) +
    ggplot2::scale_shape_manual(values = c(Protein = 21, Metabolite = 22)) +
    ggplot2::scale_fill_manual(values = c(Protein = "#8EA9BF", Metabolite = "#D4AC93")) +

    ggplot2::geom_text(data = nodes, ggplot2::aes(x = tx, y = ty, label = Label, angle = text_angle, hjust = hjust), size = 2.6, family = cfg$font_family) +

    ggplot2::coord_fixed(clip = "off") + 
    
    ggplot2::theme_void(base_family = cfg$font_family, base_size = 9) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"), 
      legend.position = "bottom", 

      plot.margin = ggplot2::margin(40, 70, 40, 70) 
    ) +
    ggplot2::labs(title = title, subtitle = paste0(nrow(e), " edges; |r| > ", cfg$rho_cutoff, "; BH FDR < ", cfg$fdr_cutoff), colour = "Correlation")
    
  if (!nrow(e)) p <- p + ggplot2::annotate("text", x = 0, y = 0, label = "No edges met both thresholds", family = cfg$font_family, size = 3)
  
  return(p)
}
for (type in c("Spearman", "Rank_adjusted_age_sex", "Rank_adjusted_age_sex_phenotype")) {
  a <- all[all$Group == "All" & all$Analysis == type, ]
  save_figure(network_plot(a, paste("Cross-omics network:", gsub("_", " ", type))), paste0("Network_", type), height = 8)
  a$Protein_label <- factor(toupper(a$Protein), levels = rev(toupper(pf)))
  a$Metabolite_label <- factor(label(a$Metabolite), levels = label(mf))
  a$Mark <- ifelse(a$Retained, "*", "")
  hp <- ggplot2::ggplot(a, ggplot2::aes(Metabolite_label, Protein_label, fill = Rho)) +
    ggplot2::geom_tile(colour = "white", linewidth = .2) +
    ggplot2::geom_text(ggplot2::aes(label = Mark), size = 3, family = cfg$font_family) +
    ggplot2::scale_fill_gradient2(low = "#537FA3", mid = "white", high = "#BF6475", midpoint = 0, limits = c(-1, 1), na.value = "#EEEEEE") +
    figure_theme() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 55, hjust = 1, size = 7)) +
    ggplot2::labs(x = NULL, y = NULL, fill = "Correlation", title = gsub("_", " ", type),
                  subtitle = "All selected pairs; * meets both effect-size and BH FDR thresholds")
  save_figure(hp, paste0("Heatmap_", type), height = 8)
}
writeLines(c(data_status, "Independent observation: participant; duplicate IDs are rejected.",
             "Spearman P values are two-sided asymptotic tests; partial-rank P values use residual degrees of freedom.",
             "BH correction covers all testable pairs separately per group/analysis; pooled correction across all analyses is additionally exported.",
             "All prespecified nodes and all qualifying edges are drawn, including disconnected nodes; there is no top-edge truncation.",
             "Unadjusted pooled correlations may be induced by phenotype differences. Category adjustment is a sensitivity analysis, not a causal estimate.",
             "Correlations do not establish mediation, mechanism, independent prediction, or the cause of an AUC gain.",
             "No additional imputation, participant sampling, model training or outcome-based feature selection was performed."),
           file.path(result_dir, "Network_interpretation.txt"))
capture.output(sessionInfo(), file = file.path(result_dir, "network_sessionInfo.txt"))
message("Network module finished. Full tests, edge tables, heatmaps and networks are in: ", result_dir)
