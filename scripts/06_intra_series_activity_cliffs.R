library(tidyverse)

dir.create("results", showWarnings = FALSE)

sar_df <- read_csv("results/sar_compound_panel.csv", show_col_types = FALSE)
X_desc <- as.matrix(sar_df %>% select(clogP, tpsa_z, mw_z, hbd_count, hba_count, starts_with("DESC_")))
X_sc <- scale(X_desc)
X_sc[is.na(X_sc)] <- 0

# Within each chemical series, find pairs of analogs with large potency shifts (delta pIC50 >= 1.2)
cliff_pairs <- map_dfr(unique(sar_df$chem_series), function(ser) {
  sub_idx <- which(sar_df$chem_series == ser)
  sub_df <- sar_df[sub_idx, ]
  sub_X  <- X_sc[sub_idx, , drop = FALSE]
  m_sub  <- nrow(sub_df)

  if (m_sub < 2) return(tibble())

  rows_out <- list()
  for (i in seq_len(m_sub - 1L)) {
    for (j in seq.int(i + 1L, m_sub)) {
      d_pic50 <- abs(sub_df$pic50[i] - sub_df$pic50[j])
      d_desc  <- sqrt(sum((sub_X[i, ] - sub_X[j, ])^2))
      cliff_index <- if (d_desc > 0.1) d_pic50 / d_desc else NA_real_

      rows_out[[length(rows_out) + 1L]] <- tibble(
        chem_series = ser,
        compound_a = sub_df$compound_id[i],
        compound_b = sub_df$compound_id[j],
        pic50_a = sub_df$pic50[i],
        pic50_b = sub_df$pic50[j],
        delta_pic50 = round(d_pic50, 3),
        descriptor_dist = round(d_desc, 3),
        cliff_ratio = round(cliff_index, 3)
      )
    }
  }
  bind_rows(rows_out)
}) %>%
  filter(!is.na(delta_pic50)) %>%
  arrange(desc(delta_pic50), desc(cliff_ratio))

write_csv(slice_head(cliff_pairs, n = 50), "results/sar_top50_activity_cliffs.csv")

cliff_summary <- cliff_pairs %>%
  group_by(chem_series) %>%
  summarise(
    n_analog_pairs = n(),
    n_large_delta_ge_1.2 = sum(delta_pic50 >= 1.2),
    max_delta_pic50 = max(delta_pic50),
    max_cliff_ratio = max(cliff_ratio, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(n_large_delta_ge_1.2), desc(max_delta_pic50))

write_csv(cliff_summary, "results/sar_series_cliff_counts.csv")
print(cliff_summary)

p_cliff <- ggplot(cliff_pairs, aes(x = descriptor_dist, y = delta_pic50, color = delta_pic50 >= 1.2)) +
  geom_point(alpha = 0.65, size = 1.8) +
  geom_hline(yintercept = 1.2, linetype = "dashed", color = "#d95f02") +
  scale_color_manual(
    values = c("TRUE" = "#d95f02", "FALSE" = "#2b5c8f"),
    labels = c("TRUE" = "Delta pIC50 >= 1.2", "FALSE" = "Delta pIC50 < 1.2")
  ) +
  labs(
    title = "Intra-Series Analog Potency Shifts vs. Descriptor Distance",
    subtitle = "Each point represents a pair of compounds within the same chemical series",
    x = "Pairwise Standardized Descriptor Distance",
    y = "Absolute Potency Difference (|Delta pIC50|)",
    color = "Shift Magnitude"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/sar_activity_cliff_scatter.png", plot = p_cliff, width = 8.2, height = 5.2, dpi = 300)
