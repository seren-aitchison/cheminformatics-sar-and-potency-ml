library(tidyverse)

dir.create("results", showWarnings = FALSE)

sar_df <- read_csv("results/sar_compound_panel.csv", show_col_types = FALSE)
X_mat <- as.matrix(sar_df %>% select(-compound_id, -chem_series, -pic50))

X_sc <- scale(X_mat)
X_sc[is.na(X_sc)] <- 0

# Mean Euclidean distance from each compound to all other compounds in standardized descriptor space
dist_mat <- as.matrix(dist(X_sc, method = "euclidean"))
diag(dist_mat) <- NA_real_
mean_nn_dist <- rowMeans(dist_mat, na.rm = TRUE)

ad_cutoff <- unname(quantile(mean_nn_dist, probs = 0.95, na.rm = TRUE))

ad_tbl <- sar_df %>%
  select(compound_id, chem_series, clogP, tpsa_z, pic50) %>%
  mutate(
    mean_descriptor_dist = round(mean_nn_dist, 3),
    ad_flag = if_else(mean_nn_dist >= ad_cutoff, "Outside 95th-Pct AD", "Within Applicability Domain")
  ) %>%
  arrange(desc(mean_descriptor_dist))

write_csv(ad_tbl, "results/sar_applicability_domain.csv")
print(head(ad_tbl, 10))

p_ad <- ggplot(ad_tbl, aes(x = reorder(compound_id, mean_descriptor_dist), y = mean_descriptor_dist, color = ad_flag)) +
  geom_point(size = 1.6, alpha = 0.85) +
  geom_hline(yintercept = ad_cutoff, linetype = "dashed", color = "#d95f02") +
  scale_color_manual(values = c("Outside 95th-Pct AD" = "#d95f02", "Within Applicability Domain" = "#2b5c8f")) +
  labs(
    title = "Chemical Descriptor Applicability Domain (AD) Audit",
    subtitle = sprintf("Mean Euclidean distance in scaled descriptor space; dashed = 95th percentile (%.2f)", ad_cutoff),
    x = "Compounds (ordered by descriptor distance)",
    y = "Mean Pairwise Descriptor Distance",
    color = "Domain Status"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "bottom"
  )

ggsave("results/sar_applicability_domain.png", plot = p_ad, width = 8.2, height = 4.8, dpi = 300)
