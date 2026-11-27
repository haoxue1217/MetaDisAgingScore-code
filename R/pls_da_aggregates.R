library(data.table)
library(mixOmics)
root <- file.path(ORIGINAL_DATA_ROOT, "metabolomic_clocks")
code <- readLines(file.path(CODE_ROOT, "R", "metabolic_aging_score_calculation_and_plots.R"), warn = FALSE)
start <- grep("metabolite_coefficients <- list", code, fixed = TRUE)
stopifnot(length(start) == 1)
stop <- which(seq_along(code) > start & trimws(code) == ")")[1]
fields5 <- names(eval(parse(text = sub("metabolite_coefficients <- ", "", code[start:stop], fixed = TRUE))))
fields6 <- c("acace","alb","glc","gp","his","ile","lac","leu","phe","pufa_fa","s_hdl_l","val","vldl_d","xxl_vldl_l")
groups <- c("NWMH","MHO","NWMO","MUO")
fit <- function(file, fields, panel) {
  dat <- fread(file, select = c("category", fields))
  x <- as.matrix(dat[, ..fields])
  ok <- rowSums(!is.finite(x)) == 0 & dat$category %in% groups
  x <- x[ok, , drop = FALSE]
  group <- factor(dat$category[ok], levels = groups)
  mod <- plsda(x, group, ncomp = 2, scale = TRUE)
  variance <- as.numeric(mod$prop_expl_var$X[1:2]) * 100
  scores <- mod$variates$X[, 1:2, drop = FALSE]
  cat(panel, nrow(x), ncol(x), variance, "\n")
  print(tapply(scores[,1],group,mean))
  summary <- rbindlist(lapply(groups, function(g) {
    score <- scores[group==g, ,drop=FALSE]
    cv <- cov(score)
    data.table(Phenotype=g, N=nrow(score), Component_1_mean=mean(score[,1]), Component_2_mean=mean(score[,2]),
               Component_1_SD=sqrt(cv[1,1]), Component_2_SD=sqrt(cv[2,2]), Component_covariance=cv[1,2])
  }))
  bins <- data.table(Phenotype=group, Component_1_bin_lower=floor(scores[,1]), Component_2_bin_lower=floor(scores[,2]))
  bins <- bins[, .(N=.N), by=names(bins)][N>=10]
  bins[, `:=`(Component_1_bin_upper=Component_1_bin_lower+1, Component_2_bin_upper=Component_2_bin_lower+1)]
  fwrite(summary, file.path(OUTPUT_ROOT, paste0(panel,"_PLS_group.csv")))
  fwrite(bins[order(Phenotype,Component_1_bin_lower,Component_2_bin_lower)], file.path(OUTPUT_ROOT, paste0(panel,"_PLS_bins.csv")))
  fwrite(data.table(Component=1:2, Percent_X_variance=variance, Features=ncol(x)), file.path(OUTPUT_ROOT, paste0(panel,"_PLS_variance.csv")))
}
fit(Sys.getenv("MDAS_METABOLIC_AGING_INPUT", unset=file.path(root, "metabolic_aging_score/aging_data_complete.csv")), fields5, "S5B")
fit(Sys.getenv("MDAS_METABOHEALTH_INPUT", unset=file.path(root, "metabohealth/metabohealth_complete.csv")), fields6, "S6B")
