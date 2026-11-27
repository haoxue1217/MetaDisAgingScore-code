Sys.setlocale("LC_ALL", "English_United States.utf8")
suppressPackageStartupMessages()
suppressPackageStartupMessages()
root <- PROJECT_ROOT
variant <- Sys.getenv("MDAS_REPEAT_VARIANT", "imputed_exact")
stopifnot(variant %in% c("imputed_exact", "native_missing"))
out <- file.path(root, "omics_validation", if (variant == "native_missing") "native_missing" else "")
dir.create(out, showWarnings = FALSE)
seeds <- 20261110L + 0:9
params <- list(objective = "multi:softprob", num_class = 4L, eval_metric = "mlogloss",
               eta = .1, max_depth = 6L, subsample = .8, colsample_bytree = .8, nthread = 4L)
nrounds <- 100L
if (variant == "native_missing") {
  params$tree_method <- "hist"; params$max_bin <- 256L; params$nthread <- 2L
}
data_note <- if (variant == "native_missing") "Input: observed values before imputation. XGBoost native handling of NA, with missing branches learned in training; fixed histogram tree algorithm. No outcome/category-assisted imputation." else "Input: existing cohort-wide imputed features. This is CONDITIONAL INTERNAL STABILITY, not a preprocessing-independent validation."
writeLines(c("Prespecified: 10 random, phenotype-stratified 70/30 participant splits.",
             paste("Seeds:", paste(seeds, collapse = ",")),
             "Seven classifiers per split, same rows, class order, inverse-frequency class weights and XGBoost settings.",
             "No tuning, best-seed selection, early stopping on test data or participant resampling before split.",
             data_note,
             "Repeated test sets overlap; SD/range across splits are descriptive, not a confidence interval from independent replications.",
             "Full is a newly trained classifier, NOT the continuous weighted MDAS score."), file.path(out, "Prespecified_analysis_plan.txt"))
input_file <- if (variant == "native_missing") file.path(root, "omics_validation/observed_features.rds") else file.path(root, "score_definitions/imputed_features.rds")
d <- readRDS(input_file)
f <- read.csv(file.path(root, "score_definitions/Saved_MDAS_feature_vectors.csv"))
blocks <- split(f$Feature, f$Block)
sets <- list(Clinical = blocks$Clinical, Protein = blocks$Proteomic, Metabolic = blocks$Metabolomic,
             Clinical_Protein = c(blocks$Clinical, blocks$Proteomic),
             Clinical_Metabolic = c(blocks$Clinical, blocks$Metabolomic),
             Protein_Metabolic = c(blocks$Proteomic, blocks$Metabolomic),
             Full = f$Feature)
classes <- c("NWMH", "MHO", "NWMO", "MUO")
stopifnot(nrow(d) == 24919L, !anyNA(d$eid), !anyDuplicated(d$eid), !anyDuplicated(f$Feature),
          !"Age" %in% f$Feature, all(f$Feature %in% names(d)))
y <- factor(d$category, levels = classes)
stopifnot(!anyNA(y), all(vapply(d[, f$Feature], is.numeric, logical(1))))
xx <- as.matrix(d[, f$Feature]); stopifnot(all(is.finite(xx) | is.na(xx)))
if (variant == "imputed_exact") stopifnot(!anyNA(xx))
input_signature <- tools::md5sum(input_file)
all_res <- all_pair <- list()
for (seed in seeds) {
  checkpoint <- file.path(out, if (seed == seeds[1]) "first_split.rds" else paste0("split_", match(seed, seeds), ".rds"))
  if (file.exists(checkpoint)) {
    z <- readRDS(checkpoint)
    stopifnot(identical(z$input_signature, input_signature), identical(z$params, params), identical(z$nrounds, nrounds), identical(z$features, sets))
    all_res[[as.character(seed)]] <- z$results; all_pair[[as.character(seed)]] <- z$pairwise
    cat("RESUME", seed, "\n"); flush.console(); next
  }
  set.seed(seed)
  tr <- sort(unlist(lapply(classes, function(cl) {ix <- which(y == cl); sample(ix, ceiling(.7 * length(ix)))})))
  te <- setdiff(seq_len(nrow(d)), tr)
  stopifnot(!any(d$eid[tr] %in% d$eid[te]), length(tr) + length(te) == nrow(d))
  yt <- factor(y[tr], levels = classes); yv <- factor(y[te], levels = classes)
  cw <- length(yt) / (4 * table(yt)); weights <- as.numeric(cw[as.character(yt)])
  results <- pairwise <- probs <- list()
  for (name in names(sets)) {
    start <- proc.time()[[3]]; ff <- sets[[name]]
    set.seed(seed + 100L)
    fit <- xgb.train(params = params,
                     data = xgb.DMatrix(as.matrix(d[tr, ff, drop = FALSE]), label = as.integer(yt) - 1L, weight = weights),
                     nrounds = nrounds, verbose = 0)
    p <- predict(fit, xgb.DMatrix(as.matrix(d[te, ff, drop = FALSE])))
    if (is.null(dim(p))) p <- matrix(p, ncol = 4L, byrow = TRUE)
    stopifnot(identical(dim(p), c(length(te), 4L)), max(abs(rowSums(p) - 1)) < 1e-5)
    colnames(p) <- classes
    z <- multiclass.roc(yv, p, direction = ">", quiet = TRUE)
    results[[name]] <- data.frame(Seed = seed, Model = name, N_train = length(tr), N_test = length(te),
                                  Features = length(ff), HandTill_AUC = as.numeric(z$auc),
                                  Accuracy = mean(classes[max.col(p, ties.method = "first")] == as.character(yv)),
                                  Seconds = proc.time()[[3]] - start)
    # Report the six pairwise discriminations that underlie the Hand-Till mean.
    pp <- combn(classes, 2, simplify = FALSE)
    pairwise[[name]] <- do.call(rbind, lapply(pp, function(cc) {
      k <- as.character(yv) %in% cc; yy <- as.character(yv[k])
      a <- as.numeric(auc(roc(yy, p[k, cc[2]], levels = cc, direction = "<", quiet = TRUE)))
      b <- as.numeric(auc(roc(yy, p[k, cc[1]], levels = cc, direction = ">", quiet = TRUE)))
      data.frame(Seed = seed, Model = name, Class1 = cc[1], Class2 = cc[2], N_pair = sum(k), Pair_AUC = (a + b) / 2)
    }))
    stopifnot(abs(mean(pairwise[[name]]$Pair_AUC) - as.numeric(z$auc)) < 1e-8)
    probs[[name]] <- p
    cat("FIT", seed, name, sprintf("AUC=%.5f", as.numeric(z$auc)),
        sprintf("%.1fs", proc.time()[[3]] - start), "\n"); flush.console()
  }
  rr <- do.call(rbind, results); pr <- do.call(rbind, pairwise)
  saveRDS(list(seed = seed, results = rr, pairwise = pr, params = params, nrounds = nrounds, features = sets,
               train_eid = d$eid[tr], test_eid = d$eid[te], test_labels = yv, probabilities = probs,
               input_signature = input_signature), checkpoint)
  all_res[[as.character(seed)]] <- rr; all_pair[[as.character(seed)]] <- pr
  write.csv(do.call(rbind, all_res), file.path(out, "All_repeat_model_results.csv"), row.names = FALSE)
  write.csv(do.call(rbind, all_pair), file.path(out, "All_repeat_pairwise_AUC.csv"), row.names = FALSE)
  cat("REPEAT_COMPLETE", seed, "\n"); flush.console()
}
r <- do.call(rbind, all_res); pr <- do.call(rbind, all_pair)
summary <- do.call(rbind, lapply(split(r, r$Model), function(a) data.frame(
  Model = a$Model[1], Repeats = nrow(a), Mean_AUC = mean(a$HandTill_AUC), SD_AUC = sd(a$HandTill_AUC),
  Minimum_AUC = min(a$HandTill_AUC), Maximum_AUC = max(a$HandTill_AUC), Mean_accuracy = mean(a$Accuracy))))
write.csv(summary, file.path(out, "Repeated_AUC_summary.csv"), row.names = FALSE)
delta <- do.call(rbind, lapply(seeds, function(seed) {
  a <- r[r$Seed == seed, ]; full <- a$HandTill_AUC[a$Model == "Full"]
  a <- a[a$Model != "Full", ]
  data.frame(Seed = seed, Comparison = paste("Full minus", a$Model), Delta_AUC = full - a$HandTill_AUC)
}))
write.csv(delta, file.path(out, "All_repeat_paired_differences.csv"), row.names = FALSE)
ds <- do.call(rbind, lapply(split(delta, delta$Comparison), function(a) data.frame(
  Comparison = a$Comparison[1], Repeats = nrow(a), Mean_delta = mean(a$Delta_AUC), SD_delta = sd(a$Delta_AUC),
  Minimum_delta = min(a$Delta_AUC), Maximum_delta = max(a$Delta_AUC), Positive_repeats = sum(a$Delta_AUC > 0))))
write.csv(ds, file.path(out, "Repeated_difference_summary.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(out, "sessionInfo.txt"))
cat("ALL_10_REPEATS_COMPLETE\n");print(summary);print(ds)
