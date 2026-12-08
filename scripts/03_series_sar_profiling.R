library(tidyverse)

dir.create("results", showWarnings = FALSE)

sar_df <- read_csv("results/sar_compound_panel.csv", show_col_types = FALSE)

series_summary <- sar_df %>%
  group_by(chem_series) %>%
  summarise(
    n_compounds = n(),
    mean_pic50 = round(mean(pic50), 3),
    sd_pic50 = round(sd(pic50), 3),
    median_pic50 = round(median(pic50), 3),
    mean_clogp = round(mean(clogP), 2),
    mean_tpsa_z = round(mean(tpsa_z), 2),
    mean_hbd = round(mean(hbd_count), 2),
    mean_hba = round(mean(hba_count), 2),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_pic50))

write_csv(series_summary, "results/sar_series_summary.csv")
print(series_summary)

p_series <- ggplot(sar_df, aes(x = reorder(chem_series, pic50, FUN = median), y = pic50, fill = chem_series)) +
  geom_boxplot(alpha = 0.75, outlier.size = 1.6, show.legend = FALSE) +
  geom_jitter(width = 0.15, alpha = 0.45, size = 1.3, color = "#222222") +
  coord_flip() +
  labs(
    title = "Potency (pIC50) Distribution Across Chemical Series",
    subtitle = "Ordered by series median pIC50 across 12 chemical series (15 analogs per series)",
    x = "Chemical Series",
    y = "Potency (pIC50)"
  ) +
  theme_minimal(base_size = 11)

ggsave("results/sar_pic50_by_series.png", plot = p_series, width = 8.4, height = 5.2, dpi = 300)

p_lip <- ggplot(sar_df, aes(x = clogP, y = pic50, color = chem_series)) +
  geom_point(alpha = 0.8, size = 2.0) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7, linetype = "dashed") +
  labs(
    title = "Lipophilicity (clogP) vs. Potency (pIC50) Across Series",
    subtitle = "Compound-level potency plotted against calculated clogP with per-series trend lines",
    x = "Calculated clogP",
    y = "Potency (pIC50)",
    color = "Series"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

ggsave("results/sar_clogp_vs_pic50.png", plot = p_lip, width = 8.4, height = 5.4, dpi = 300)
