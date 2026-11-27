X_matrix <- as.matrix(imputed_data[, all_features])
cor_matrix <- cor(X_matrix, use = "pairwise.complete.obs")

# (|r| > 0.9)
high_cor <- which(abs(cor_matrix) > 0.9 & abs(cor_matrix) < 1, arr.ind = TRUE)
high_cor <- high_cor[high_cor[,1] < high_cor[,2], ]

if(nrow(high_cor) > 0) {
  high_cor_pairs <- data.frame(
    Feature1 = colnames(cor_matrix)[high_cor[,1]],
    Feature2 = colnames(cor_matrix)[high_cor[,2]],
    Correlation = round(cor_matrix[high_cor], 3)
  ) %>% arrange(desc(abs(Correlation)))
  print(high_cor_pairs, n = 50)
  
  cat(sprintf("\nHighly correlated feature pairs: %d\n", nrow(high_cor_pairs)))
} else {
}

cor_vals <- cor_matrix[lower.tri(cor_matrix)]

top_20 <- var_imp$Feature[1:20]
X_top20 <- X_matrix[, top_20]

vif_simple <- function(X) {
  vif_vals <- numeric(ncol(X))
  names(vif_vals) <- colnames(X)
  for(i in 1:ncol(X)) {
    fit <- lm(X[,i] ~ X[,-i])
    r2 <- summary(fit)$r.squared
    vif_vals[i] <- 1 / (1 - r2)
  }
  return(vif_vals)
}

vif_top <- vif_simple(X_top20)
print(sort(vif_top, decreasing = TRUE))

cat(sprintf("\nVIF > 5  feature count: %d\n", sum(vif_top > 5)))
cat(sprintf("VIF > 10  feature count: %d\n", sum(vif_top > 10)))
