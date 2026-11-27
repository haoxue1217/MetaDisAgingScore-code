need_packages <- function(x) {
  absent <- x[!vapply(x, requireNamespace, logical(1), quietly = TRUE)]
  if (length(absent)) stop("Install these packages first: ", paste(absent, collapse = ", "))
}
write_table <- function(x, name) {
  write.csv(x, file.path(result_dir, name), row.names = FALSE, na = "", fileEncoding = "UTF-8")
}
load_feature_tables <- function() {
  f <- read.csv(file.path(cfg$project, cfg$feature_file), stringsAsFactors = FALSE)
  w <- read.csv(file.path(cfg$project, cfg$importance_file), stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(f$Feature), !anyDuplicated(w$Feature))
  i <- match(f$Feature, w$Feature)
  if (anyNA(i)) stop("Missing feature importance; do not silently treat it as zero.")
  f$Gain <- w$Gain[i]
  if (any(!is.finite(f$Gain) | f$Gain < 0)) stop("Invalid gain values.")
  # For +/-1 SHAP directions, abs(signed gain) has the same ranking as Gain.
  f$Importance <- f$Gain
  if ("Overall" %in% names(w)) {
    f$Direction <- w$Overall[i]
    if (any(!f$Direction %in% c(-1, 0, 1))) stop("Invalid SHAP direction.")
    f$Importance <- abs(f$Gain * f$Direction)
  }
  f$Abs_weight <- f$Importance / sum(f$Importance)
  f <- f[order(f$Block, -f$Importance, f$Feature), ]
  f$Within_block_rank <- ave(seq_len(nrow(f)), f$Block, FUN = seq_along)
  write_table(f, "All_features_ranked.csv")
  f
}
choose_top <- function(f, block, k) {
  a <- f[f$Block == block, ]; a <- a[order(-a$Importance, a$Feature), ]
  if (k >= nrow(a)) stop("Top-k must be smaller than its background: ", block)
  head(a$Feature, k)
}
read_annotations <- function() {
  a <- read.csv(file.path(cfg$project, cfg$metabolite_annotation), stringsAsFactors = FALSE, na.strings = c("", "NA"))
  stopifnot(!anyDuplicated(a$Feature))
  a$Reviewed <- !is.na(a$Reviewed) & tolower(as.character(a$Reviewed)) %in% c("true", "1", "yes")
  a$Is_single_compound <- !is.na(a$Is_single_compound) & tolower(as.character(a$Is_single_compound)) %in% c("true", "1", "yes")
  a
}
figure_theme <- function() {
  ggplot2::theme_classic(base_size = 9, base_family = cfg$font_family) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   axis.title = ggplot2::element_text(size = 9),
                   legend.title = ggplot2::element_text(size = 8),
                   legend.text = ggplot2::element_text(size = 8),
                   plot.margin = ggplot2::margin(10, 12, 10, 10))
}
save_figure <- function(p, name, width = 7.2, height = 5.5) {
  if (!capabilities("cairo")) stop("Cairo required for editable PDF export.")
  grDevices::cairo_pdf(file.path(result_dir, paste0(name, ".pdf")), width = width, height = height,
                       family = cfg$font_family, bg = "white")
  tryCatch(print(p), finally = grDevices::dev.off())
  if (requireNamespace("svglite", quietly = TRUE)) {
    svglite::svglite(file.path(result_dir, paste0(name, ".svg")), width = width, height = height, bg = "white")
    tryCatch(print(p), finally = grDevices::dev.off())
  }
  ggplot2::ggsave(file.path(result_dir, paste0(name, ".png")), p, width = width, height = height,
                  dpi = 400, bg = "white")
}
empty_panel <- function(title, message) {
  ggplot2::ggplot(data.frame(x = 0, y = 0), ggplot2::aes(x, y)) +
    ggplot2::geom_text(label = message, family = cfg$font_family, size = 3.1) +
    ggplot2::theme_void(base_family = cfg$font_family) + ggplot2::labs(title = title)
}
ora <- function(selected, universe, term2gene, term_names, min_size, max_size = Inf) {
  universe <- unique(as.character(universe)); selected <- intersect(unique(as.character(selected)), universe)
  t <- unique(term2gene[, c("Term", "ID")]); t$ID <- as.character(t$ID)
  t <- t[t$ID %in% universe, ]; sets <- split(t$ID, t$Term)
  # Retain ALL assay-eligible mapped features as background, including features
  # without an annotation in this database. This background rule is explicit.
  M <- length(universe); n <- length(selected)
  if (!M || !n || n >= M) return(data.frame())
  rr <- lapply(names(sets), function(term) {
    s <- unique(sets[[term]]); K <- length(s); hits <- intersect(s, selected); k <- length(hits)
    if (K < min_size || K > max_size) return(NULL)
    data.frame(Term = term, Description = term_names$Description[match(term, term_names$Term)],
               Background_N = M, Selected_N = n, Term_background_N = K, Count = k,
               Fold_enrichment = (k / n) / (K / M),
               P = phyper(k - 1L, K, M - K, n, lower.tail = FALSE),
               Hits = paste(hits, collapse = ";"))
  })
  rr <- Filter(Negate(is.null), rr)
  if (!length(rr)) return(data.frame())
  r <- do.call(rbind, rr)
  # Include zero-hit testable pathways (P=1) in the BH family.
  r$FDR <- p.adjust(r$P, method = "BH")
  r[order(r$FDR, -r$Count, r$Term), ]
}
enrichment_plot <- function(r, title) {
  if (!nrow(r)) return(empty_panel(title, "No testable pathways / mapping incomplete"))
  q <- head(r[r$FDR < cfg$fdr_cutoff & r$Count >= 2L, ], 12L)
  if (!nrow(q)) return(empty_panel(title, "No pathways met BH FDR < 0.05 and >=2 hits"))
  q$Label <- vapply(q$Description, function(z) paste(strwrap(z, 42), collapse = "\n"), "")
  q$Label <- factor(q$Label, levels = rev(unique(q$Label)))
  ggplot2::ggplot(q, ggplot2::aes(Fold_enrichment, Label, size = Count,
                                  colour = -log10(pmax(FDR, .Machine$double.xmin)))) +
    ggplot2::geom_point(alpha = .95) +
    ggplot2::scale_colour_gradient(low = "#9EBCD3", high = "#98495E") +
    ggplot2::scale_size_continuous(range = c(2, 5)) + figure_theme() +
    ggplot2::labs(title = title, x = "Fold enrichment", y = NULL,
                  colour = "-log10(BH FDR)", size = "Hits")
}
