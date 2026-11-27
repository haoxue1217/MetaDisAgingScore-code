set.seed(20251130)
ml_data_all <- imputed_data[c(all_features, "category")]
ml_data_all <- ml_data_all[complete.cases(ml_data_all[all_features]), ]

category_mapping <- data.frame(
  category = c("MHO", "MUO", "NWMH", "NWMO"),
  code = 0:3)
ml_data_all$category <- factor(ml_data_all$category, 
                              levels = category_mapping$category,
                              labels = category_mapping$category)

set.seed(20251130)
ml_data_all <- imputed_data[c(all_features, "category")]
ml_data_all <- ml_data_all[complete.cases(ml_data_all[all_features]), ]

category_mapping <- data.frame(
  category = c("MHO", "MUO", "NWMH", "NWMO"),
  code = 0:3)
ml_data_all$category <- factor(ml_data_all$category, 
                               levels = category_mapping$category,
                               labels = category_mapping$category)
print(round(prop.table(table(ml_data_all$category)) * 100, 1))

train_idx <- createDataPartition(ml_data_all$category, p = 0.7, list = FALSE)
train_data_raw <- ml_data_all[train_idx, ]
test_data <- ml_data_all[-train_idx, ]
train_data_balanced <- SmoteClassif(category ~ ., 
                                    dat = train_data_raw, 
                                    C.perc = list(NWMO = 3, NWMH = 1.5, MHO = 0.8, MUO = 0.8),
                                    k = 5, dist = "HEOM")
print(round(prop.table(table(train_data_balanced$category)) * 100, 1))

y_train <- as.numeric(train_data_balanced$category) - 1
y_test <- as.numeric(test_data$category) - 1
X_train <- as.matrix(train_data_balanced[all_features])
X_test <- as.matrix(test_data[all_features])

param_grid <- expand.grid(
  eta = c(0.01, 0.1, 0.3),
  max_depth = c(3, 6, 9),
  gamma = c(0, 0.1, 0.2),
  subsample = c(0.6, 0.8, 1),
  colsample_bytree = c(0.6, 0.8, 1)
)

best_score <- -Inf
best_params <- NULL
best_model <- NULL
cv_results <- list()
for(i in 1:nrow(param_grid)) {
  params <- param_grid[i, ]
  cat(sprintf("\nEvaluating parameter setting %d/%d: eta=%.2f, max_depth=%d, gamma=%.1f, subsample=%.1f, colsample=%.1f\n",
              i, nrow(param_grid), params$eta, params$max_depth, 
              params$gamma, params$subsample, params$colsample_bytree))
  
  fold_scores <- numeric(5)
  folds <- createFolds(y_train, k = 5)
  
  for (fold in 1:5) {

    val_idx <- folds[[fold]]
    X_cv_train <- X_train[-val_idx, ]
    y_cv_train <- y_train[-val_idx]
    X_val <- X_train[val_idx, ]
    y_val <- y_train[val_idx]

    model <- xgboost(
      data = X_cv_train,
      label = y_cv_train,
      params = list(
        objective = "multi:softprob",
        num_class = 4,
        eval_metric = "mlogloss",
        eta = params$eta,
        max_depth = params$max_depth,
        gamma = params$gamma,
        subsample = params$subsample,
        colsample_bytree = params$colsample_bytree
      ),
      nrounds = 100,
      verbose = 0,
      early_stopping_rounds = 10
    )

    preds <- predict(model, X_val, reshape = TRUE)
    pred_labels <- max.col(preds) - 1
    
    cm <- confusionMatrix(
      factor(pred_labels, levels = 0:3, labels = category_mapping$category),
      factor(y_val, levels = 0:3, labels = category_mapping$category)
    )

    fold_score <- cm$overall["Accuracy"]
    fold_scores[fold] <- ifelse(is.na(fold_score), 0, fold_score)
  }
  
  mean_score <- mean(fold_scores)
  
  if(mean_score > best_score) {
    best_score <- mean_score
    best_params <- params
  }
}
print(best_params)
final_model <- xgboost(
  data = X_train,
  label = y_train,
  params = list(
    objective = "multi:softprob",
    num_class = 4,
    eval_metric = "mlogloss",
    eta = best_params$eta,
    max_depth = best_params$max_depth,
    gamma = best_params$gamma,
    subsample = best_params$subsample,
    colsample_bytree = best_params$colsample_bytree
  ),
  nrounds = 100,
  verbose = 1,
  early_stopping_rounds = 10
)

test_preds <- predict(final_model, X_test, reshape = TRUE)
test_labels <- max.col(test_preds) - 1

test_cm <- confusionMatrix(
  factor(test_labels, levels = 0:3, labels = category_mapping$category),
  factor(y_test, levels = 0:3, labels = category_mapping$category)
)

train_preds <- predict(final_model, X_train, reshape = TRUE)
train_labels <- max.col(train_preds) - 1
train_cm <- confusionMatrix(
  factor(train_labels, levels = 0:3, labels = category_mapping$category),
  factor(y_train, levels = 0:3, labels = category_mapping$category)
)
print(round(prop.table(table(test_data$category)) * 100, 1))
cat("Kappa:", round(test_cm$overall["Kappa"], 4), "\n")
for(i in 1:4) {
  class_name <- category_mapping$category[i]
  metrics <- test_cm$byClass[i,]
  
  cat(sprintf("Phenotype %s\n", class_name))
}

var_imp <- xgb.importance(feature_names = all_features, model = final_model)
write.csv(var_imp,analysis_output("multi_omics/category/XGBost_final.csv"),row.names = FALSE)
print(var_imp[1:20, ])
