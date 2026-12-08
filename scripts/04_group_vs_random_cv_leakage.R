library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

sar_df <- read_csv("results/sar_compound_panel.csv", show_col_types = FALSE)
X_mat <- as.matrix(sar_df %>% select(-compound_id, -chem_series, -pic50))
y_vec <- sar_df$pic50
groups_vec <- sar_df$chem_series
n_cmpd <- nrow(sar_df)
n_folds <- 6L

eval_split_cv <- function(fold_vec) {
  oof_ridge <- numeric(n_cmpd)
  oof_lasso <- numeric(n_cmpd)

  for (f in seq_len(n_folds)) {
    tr <- which(fold_vec != f)
    te <- which(fold_vec == f)

    X_tr <- X_mat[tr, , drop = FALSE]
    y_tr <- y_vec[tr]
    X_te <- X_mat[te, , drop = FALSE]

    tr_means <- colMeans(X_tr)
    tr_sds   <- apply(X_tr, 2, sd)
    tr_sds[tr_sds == 0 | is.na(tr_sds)] <- 1

    X_tr_sc <- scale(X_tr, center = tr_means, scale = tr_sds)
    X_te_sc <- scale(X_te, center = tr_means, scale = tr_sds)

    cv_r <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "gaussian", alpha = 0, nfolds = 5)
    cv_l <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "gaussian", alpha = 1, nfolds = 5)

    oof_ridge[te] <- as.numeric(predict(cv_r, newx = X_te_sc, s = "lambda.min"))
    oof_lasso[te] <- as.numeric(predict(cv_l, newx = X_te_sc, s = "lambda.min"))
  }

  calc_rmse <- function(pred) sqrt(mean((pred - y_vec)^2))
  calc_r2   <- function(pred) 1 - sum((y_vec - pred)^2) / sum((y_vec - mean(y_vec))^2)

  tibble(
    model = c("Ridge (alpha = 0)", "Lasso (alpha = 1)"),
    oof_rmse = round(c(calc_rmse(oof_ridge), calc_rmse(oof_lasso)), 4),
    oof_r2   = round(c(calc_r2(oof_ridge), calc_r2(oof_lasso)), 4)
  )
}

# 1. Chemical-series grouped folds
unique_groups <- sample(unique(groups_vec))
group_map <- setNames(rep(seq_len(n_folds), length.out = length(unique_groups)), unique_groups)
group_folds <- unname(group_map[groups_vec])

# 2. Naive random folds (allows series analogs across train/test)
random_folds <- sample(rep(seq_len(n_folds), length.out = n_cmpd))

leakage_tbl <- bind_rows(
  eval_split_cv(group_folds) %>% mutate(split_strategy = "Group CV (Held-Out Series)"),
  eval_split_cv(random_folds) %>% mutate(split_strategy = "Random CV (Mixed Series)")
) %>%
  select(split_strategy, model, oof_rmse, oof_r2)

write_csv(leakage_tbl, "results/sar_group_vs_random_cv.csv")
print(leakage_tbl)

p_leak <- ggplot(leakage_tbl, aes(x = model, y = oof_rmse, fill = split_strategy)) +
  geom_col(position = position_dodge(width = 0.65), width = 0.55) +
  geom_text(
    aes(label = sprintf("%.3f", oof_rmse)),
    position = position_dodge(width = 0.65),
    vjust = -0.35,
    size = 3.5
  ) +
  scale_y_continuous(limits = c(0, max(leakage_tbl$oof_rmse) * 1.2)) +
  labs(
    title = "Series Leakage Audit: Group CV vs. Random CV RMSE",
    subtitle = "Higher RMSE under Group CV reflects honest out-of-series generalization without analog leakage",
    x = "Regularized Regression Model",
    y = "Out-of-Fold RMSE (pIC50 units)",
    fill = "Validation Scheme"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/sar_group_vs_random_cv.png", plot = p_leak, width = 8.0, height = 5.0, dpi = 300)
