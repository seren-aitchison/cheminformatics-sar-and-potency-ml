library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

# Simulate a medicinal chemistry SAR panel across 12 chemical series (180 compounds)
n_series <- 12L
compounds_per_series <- 15L
n_cmpd <- n_series * compounds_per_series
n_desc <- 45L

series_ids <- rep(sprintf("SERIES_%02d", seq_len(n_series)), each = compounds_per_series)

# Series-level baseline shift + compound-level physicochemical/topological descriptors
series_shift <- setNames(rnorm(n_series, mean = 0, sd = 0.65), sprintf("SERIES_%02d", seq_len(n_series)))

X_desc <- matrix(rnorm(n_cmpd * n_desc, mean = 0, sd = 1), nrow = n_cmpd, ncol = n_desc)
colnames(X_desc) <- sprintf("DESC_%02d", seq_len(n_desc))

# Key medicinal chemistry descriptors: clogP, TPSA_scaled, MW_scaled, HBD, HBA
medchem_df <- tibble(
  compound_id = sprintf("CMPD_%03d", seq_len(n_cmpd)),
  chem_series = series_ids,
  clogP       = rnorm(n_cmpd, mean = 2.8, sd = 1.1) + 0.35 * series_shift[series_ids],
  tpsa_z      = rnorm(n_cmpd, mean = 0.0, sd = 1.0) - 0.25 * series_shift[series_ids],
  mw_z        = rnorm(n_cmpd, mean = 0.0, sd = 1.0),
  hbd_count   = rpois(n_cmpd, lambda = 1.5),
  hba_count   = rpois(n_cmpd, lambda = 4.0)
)

# True pIC50 potency depends on series shift + sparse descriptor/physicochemical signal
true_pic50 <- 6.4 +
  series_shift[series_ids] +
  0.42 * (medchem_df$clogP - 2.8) -
  0.34 * medchem_df$tpsa_z +
  0.48 * X_desc[, 1] -
  0.38 * X_desc[, 2] +
  rnorm(n_cmpd, mean = 0, sd = 0.40)

sar_dataset <- medchem_df %>%
  mutate(pic50 = round(true_pic50, 3)) %>%
  bind_cols(as_tibble(X_desc))

write_csv(sar_dataset, "results/sar_compound_panel.csv")

# Group-aware 6-fold CV (each fold holds out 2 full chemical series)
X_mat <- as.matrix(sar_dataset %>% select(-compound_id, -chem_series, -pic50))
y_vec <- sar_dataset$pic50
groups_vec <- sar_dataset$chem_series
unique_groups <- sample(unique(groups_vec))
n_folds <- 6L
group_to_fold <- setNames(rep(seq_len(n_folds), length.out = length(unique_groups)), unique_groups)
fold_id <- unname(group_to_fold[groups_vec])

oof_mean  <- numeric(n_cmpd)
oof_ridge <- numeric(n_cmpd)
oof_lasso <- numeric(n_cmpd)

for (f in seq_len(n_folds)) {
  tr <- which(fold_id != f)
  te <- which(fold_id == f)

  X_tr <- X_mat[tr, , drop = FALSE]
  y_tr <- y_vec[tr]
  X_te <- X_mat[te, , drop = FALSE]

  tr_means <- colMeans(X_tr)
  tr_sds   <- apply(X_tr, 2, sd)
  tr_sds[tr_sds == 0 | is.na(tr_sds)] <- 1

  X_tr_sc <- scale(X_tr, center = tr_means, scale = tr_sds)
  X_te_sc <- scale(X_te, center = tr_means, scale = tr_sds)

  oof_mean[te] <- rep(mean(y_tr), length(te))

  cv_r <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "gaussian", alpha = 0, nfolds = 5)
  cv_l <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "gaussian", alpha = 1, nfolds = 5)

  oof_ridge[te] <- as.numeric(predict(cv_r, newx = X_te_sc, s = "lambda.min"))
  oof_lasso[te] <- as.numeric(predict(cv_l, newx = X_te_sc, s = "lambda.min"))
}

calc_rmse <- function(pred) sqrt(mean((pred - y_vec)^2))
calc_r2   <- function(pred) 1 - sum((y_vec - pred)^2) / sum((y_vec - mean(y_vec))^2)

group_cv_metrics <- tibble(
  model = c("Training Mean Baseline", "Group-CV Ridge (alpha = 0)", "Group-CV Lasso (alpha = 1)"),
  n_compounds = n_cmpd,
  n_chemical_series = n_series,
  group_folds = n_folds,
  oof_rmse = round(c(calc_rmse(oof_mean), calc_rmse(oof_ridge), calc_rmse(oof_lasso)), 4),
  oof_r2   = round(c(calc_r2(oof_mean), calc_r2(oof_ridge), calc_r2(oof_lasso)), 4)
)

write_csv(group_cv_metrics, "results/sar_group_cv_metrics.csv")
print(group_cv_metrics)

p_sar_cv <- ggplot(group_cv_metrics, aes(x = reorder(model, -oof_rmse), y = oof_rmse, fill = model)) +
  geom_col(width = 0.55, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%.3f (R2=%.2f)", oof_rmse, oof_r2)), hjust = -0.08, size = 3.5) +
  coord_flip(ylim = c(0, max(group_cv_metrics$oof_rmse) * 1.32)) +
  labs(
    title = "Chemical-Series Group CV Benchmark for pIC50 Prediction",
    subtitle = "Entire chemical series held out per fold to prevent analog leakage across train/test splits",
    x = NULL,
    y = "Out-of-Fold RMSE (pIC50 units)"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/sar_group_cv_rmse.png", plot = p_sar_cv, width = 8.2, height = 4.8, dpi = 300)
