library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

sar_df <- read_csv("results/sar_compound_panel.csv", show_col_types = FALSE)
ad_df  <- read_csv("results/sar_applicability_domain.csv", show_col_types = FALSE)

merged_df <- sar_df %>%
  left_join(ad_df %>% select(compound_id, mean_descriptor_dist, ad_flag), by = "compound_id")

X_mat <- as.matrix(merged_df %>% select(-compound_id, -chem_series, -pic50, -mean_descriptor_dist, -ad_flag))
y_vec <- merged_df$pic50
groups_vec <- merged_df$chem_series

unique_groups <- sample(unique(groups_vec))
n_folds <- 6L
group_map <- setNames(rep(seq_len(n_folds), length.out = length(unique_groups)), unique_groups)
fold_id <- unname(group_map[groups_vec])

oof_pred <- numeric(nrow(merged_df))
for (f in seq_len(n_folds)) {
  tr <- which(fold_id != f)
  te <- which(fold_id == f)

  mu <- colMeans(X_mat[tr, , drop = FALSE])
  sd_v <- apply(X_mat[tr, , drop = FALSE], 2, sd)
  sd_v[sd_v == 0 | is.na(sd_v)] <- 1

  X_tr_sc <- scale(X_mat[tr, , drop = FALSE], center = mu, scale = sd_v)
  X_te_sc <- scale(X_mat[te, , drop = FALSE], center = mu, scale = sd_v)

  cv_fit <- cv.glmnet(x = X_tr_sc, y = y_vec[tr], family = "gaussian", alpha = 0.5, nfolds = 5)
  oof_pred[te] <- as.numeric(predict(cv_fit, newx = X_te_sc, s = "lambda.min"))
}

audit_df <- merged_df %>%
  mutate(
    oof_pred_pic50 = round(oof_pred, 3),
    abs_error = abs(pic50 - oof_pred_pic50),
    sq_error = (pic50 - oof_pred_pic50)^2
  )

ad_error_summary <- audit_df %>%
  group_by(ad_flag) %>%
  summarise(
    n_compounds = n(),
    rmse = round(sqrt(mean(sq_error)), 4),
    mae = round(mean(abs_error), 4),
    mean_dist = round(mean(mean_descriptor_dist), 3),
    .groups = "drop"
  )

write_csv(ad_error_summary, "results/sar_ad_error_audit.csv")
print(ad_error_summary)

p_ad_err <- ggplot(audit_df, aes(x = ad_flag, y = abs_error, fill = ad_flag)) +
  geom_boxplot(alpha = 0.82, show.legend = FALSE) +
  labs(
    title = "Group-CV Absolute Prediction Error by Applicability Domain Status",
    subtitle = "Tests whether compounds outside the 95th-pct descriptor domain incur larger errors",
    x = "Applicability Domain Flag",
    y = "Absolute Error (|Observed - OOF Predicted pIC50|)"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/sar_ad_error_boxplot.png", plot = p_ad_err, width = 7.8, height = 4.6, dpi = 300)
