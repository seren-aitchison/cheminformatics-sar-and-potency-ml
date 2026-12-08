library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

sar_df <- read_csv("results/sar_compound_panel.csv", show_col_types = FALSE)

# Define active hit compounds as pIC50 >= 7.0 (100 nM or more potent)
hit_threshold <- 7.0
y_cls <- if_else(sar_df$pic50 >= hit_threshold, 1L, 0L)

X_mat <- as.matrix(sar_df %>% select(-compound_id, -chem_series, -pic50))
groups_vec <- sar_df$chem_series
n_cmpd <- nrow(sar_df)
n_folds <- 6L

unique_groups <- sample(unique(groups_vec))
group_map <- setNames(rep(seq_len(n_folds), length.out = length(unique_groups)), unique_groups)
fold_id <- unname(group_map[groups_vec])

oof_prob_lasso <- numeric(n_cmpd)
oof_prob_ridge <- numeric(n_cmpd)
oof_base_pred  <- integer(n_cmpd)

for (f in seq_len(n_folds)) {
  tr <- which(fold_id != f)
  te <- which(fold_id == f)

  X_tr <- X_mat[tr, , drop = FALSE]
  y_tr <- y_cls[tr]
  X_te <- X_mat[te, , drop = FALSE]

  tr_means <- colMeans(X_tr)
  tr_sds   <- apply(X_tr, 2, sd)
  tr_sds[tr_sds == 0 | is.na(tr_sds)] <- 1

  X_tr_sc <- scale(X_tr, center = tr_means, scale = tr_sds)
  X_te_sc <- scale(X_te, center = tr_means, scale = tr_sds)

  maj_cls <- if (mean(y_tr) >= 0.5) 1L else 0L
  oof_base_pred[te] <- rep(maj_cls, length(te))

  cv_r <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "binomial", alpha = 0, nfolds = 5)
  cv_l <- cv.glmnet(x = X_tr_sc, y = y_tr, family = "binomial", alpha = 1, nfolds = 5)

  oof_prob_ridge[te] <- as.numeric(predict(cv_r, newx = X_te_sc, s = "lambda.min", type = "response"))
  oof_prob_lasso[te] <- as.numeric(predict(cv_l, newx = X_te_sc, s = "lambda.min", type = "response"))
}

calc_cls_metrics <- function(pred_cls, name_str) {
  tp <- sum(pred_cls == 1L & y_cls == 1L)
  fp <- sum(pred_cls == 1L & y_cls == 0L)
  tn <- sum(pred_cls == 0L & y_cls == 0L)
  fn <- sum(pred_cls == 0L & y_cls == 1L)

  acc  <- (tp + tn) / n_cmpd
  prec <- if ((tp + fp) > 0) tp / (tp + fp) else 0
  rec  <- if ((tp + fn) > 0) tp / (tp + fn) else 0
  f1   <- if ((prec + rec) > 0) 2 * prec * rec / (prec + rec) else 0

  tibble(
    model = name_str,
    active_prevalence = round(mean(y_cls), 3),
    accuracy = round(acc, 3),
    precision = round(prec, 3),
    recall = round(rec, 3),
    f1_score = round(f1, 3)
  )
}

hit_metrics <- bind_rows(
  calc_cls_metrics(oof_base_pred, "Majority Class Baseline"),
  calc_cls_metrics(if_else(oof_prob_ridge >= 0.5, 1L, 0L), "Group-CV Ridge Classifier"),
  calc_cls_metrics(if_else(oof_prob_lasso >= 0.5, 1L, 0L), "Group-CV Lasso Classifier")
)

write_csv(hit_metrics, "results/sar_active_hit_classification.csv")
print(hit_metrics)

p_hit <- hit_metrics %>%
  select(model, accuracy, precision, recall, f1_score) %>%
  pivot_longer(cols = -model, names_to = "metric", values_to = "score") %>%
  ggplot(aes(x = metric, y = score * 100, fill = model)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.58) +
  scale_y_continuous(limits = c(0, 105)) +
  labs(
    title = "Group-CV Active Hit Classification (pIC50 >= 7.0)",
    subtitle = "Out-of-series classification performance across accuracy, precision, recall, and F1",
    x = "Classification Metric",
    y = "Score (%)",
    fill = "Model"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/sar_active_hit_metrics.png", plot = p_hit, width = 8.2, height = 5.0, dpi = 300)
