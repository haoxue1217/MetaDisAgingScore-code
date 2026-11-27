score_weights <- function(model, held_out_features, class_order) {
  stopifnot(length(class_order) == 4L,
            setequal(class_order, c("MHO", "MUO", "NWMH", "NWMO")))
  gains <- xgboost::xgb.importance(feature_names = colnames(held_out_features), model = model)
  shap <- shapviz::get_shap_values(shapviz::shapviz(model, X_pred = held_out_features))
  unhealthy <- match(c("MUO", "NWMO"), class_order)
  healthy <- match(c("MHO", "NWMH"), class_order)
  contrast <- (shap[[unhealthy[1]]] + shap[[unhealthy[2]]]) -
    (shap[[healthy[1]]] + shap[[healthy[2]]])
  gains$Direction <- vapply(gains$Feature, function(feature) {
    r <- suppressWarnings(cor(held_out_features[, feature], contrast[, feature],
                              method = "spearman", use = "complete.obs"))
    ifelse(is.na(r), 0, sign(r))
  }, numeric(1))
  gains$Signed_Gain <- gains$Gain * gains$Direction
  stopifnot(sum(abs(gains$Signed_Gain)) > 0)
  gains$Weight <- gains$Signed_Gain / sum(abs(gains$Signed_Gain))
  gains
}

apply_mdas <- function(data, weights, feature_means, feature_sds) {
  selected <- weights[weights$Direction != 0, ]
  features <- selected$Feature
  x <- as.matrix(as.data.frame(data)[, features, drop = FALSE])
  usable <- is.finite(feature_sds[features]) & feature_sds[features] > 0
  z <- matrix(0, nrow(x), ncol(x))
  if (any(usable)) {
    z[, usable] <- sweep(sweep(x[, usable, drop = FALSE], 2L,
                               feature_means[features][usable], "-"),
                         2L, feature_sds[features][usable], "/")
  }
  raw <- rowSums(sweep(z, 2L, selected$Weight, "*"), na.rm = TRUE)
  data.frame(raw = raw, INT = qnorm((rank(raw) - 0.5) / length(raw)))
}

# MDAS classes: MHO, MUO, NWMH, NWMO.
# MDAS_clean classes: NWMH, MHO, NWMO, MUO.
# SHAP signs were estimated using 7,474 held-out participants for both scores.

fit_mdas_clean <- function(training_data, test_data, features) {
  removed <- c("glucose", "p23470_i0", "p23494_i0", "p23593_i0", "p23618_i0",
               "p23623_i0", "p23556_i0", "p23573_i0", "p23576_i0", "p23631_i0")
  retained <- setdiff(features, removed)
  classes <- c("NWMH", "MHO", "NWMO", "MUO")
  label <- match(training_data$category, classes) - 1L
  train_x <- as.matrix(as.data.frame(training_data)[, retained, drop = FALSE])
  test_x <- as.matrix(as.data.frame(test_data)[, retained, drop = FALSE])
  set.seed(20260519)
  model <- xgboost::xgb.train(
    params = list(objective = "multi:softprob", num_class = 4, eta = 0.1,
                  max_depth = 6, subsample = 0.8, colsample_bytree = 0.8),
    data = xgboost::xgb.DMatrix(train_x, label = label), nrounds = 100, verbose = 0
  )
  list(model = model, weights = score_weights(model, test_x, classes))
}
