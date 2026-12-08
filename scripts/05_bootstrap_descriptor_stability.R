library(tidyverse)
library(glmnet)

dir.create("results", showWarnings = FALSE)
set.seed(42)

sar_df <- read_csv("results/sar_compound_panel.csv", show_col_types = FALSE)
X_mat <- as.matrix(sar_df %>% select(-compound_id, -chem_series, -pic50))
y_vec <- sar_df$pic50
n_cmpd <- nrow(sar_df)
n_boot <- 150L
feat_names <- colnames(X_mat)

sel_counts <- setNames(integer(length(feat_names)), feat_names)
coef_sums  <- setNames(numeric(length(feat_names)), feat_names)

for (b in seq_len(n_boot)) {
  idx_b <- sample(seq_len(n_cmpd), size = n_cmpd, replace = TRUE)
  Xb <- X_mat[idx_b, , drop = FALSE]
  yb <- y_vec[idx_b]

  sd_b <- apply(Xb, 2, sd)
  sd_b[sd_b == 0 | is.na(sd_b)] <- 1
  Xb_sc <- scale(Xb, center = colMeans(Xb), scale = sd_b)

  cv_fit <- cv.glmnet(x = Xb_sc, y = yb, family = "gaussian", alpha = 1, nfolds = 5)
  coefs <- as.numeric(coef(cv_fit, s = "lambda.min"))[-1]

  nz <- which(abs(coefs) > 0)
  if (length(nz) > 0) {
    sel_counts[nz] <- sel_counts[nz] + 1L
    coef_sums[nz]  <- coef_sums[nz] + coefs[nz]
  }
}

stability_tbl <- tibble(
  descriptor = feat_names,
  selection_freq = round(sel_counts / n_boot, 3),
  n_selected = as.integer(sel_counts),
  mean_nonzero_coef = round(if_else(sel_counts > 0, coef_sums / pmax(sel_counts, 1L), 0), 4)
) %>%
  arrange(desc(selection_freq), desc(abs(mean_nonzero_coef)))

write_csv(stability_tbl, "results/sar_bootstrap_descriptor_stability.csv")
print(head(stability_tbl, 12))

top15_stab <- stability_tbl %>% slice_head(n = 15)

p_stab <- ggplot(top15_stab, aes(x = reorder(descriptor, selection_freq), y = selection_freq * 100)) +
  geom_col(fill = "#2b5c8f", width = 0.62) +
  geom_text(aes(label = sprintf("%.0f%%", selection_freq * 100)), hjust = -0.15, size = 3.4) +
  coord_flip(ylim = c(0, 112)) +
  labs(
    title = "Top 15 SAR Descriptors by Bootstrap Lasso Selection Frequency",
    subtitle = sprintf("Across %d bootstrap resamples at lambda.min", n_boot),
    x = "Molecular / Physicochemical Descriptor",
    y = "Selection Frequency (% of Resamples)"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/sar_bootstrap_descriptor_stability.png", plot = p_stab, width = 8.2, height = 5.2, dpi = 300)
