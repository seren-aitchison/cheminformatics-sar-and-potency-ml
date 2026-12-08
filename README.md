# Cheminformatics SAR & Potency Modeling in R

Reproducible R pipeline for structure-activity relationship (`SAR`) potency (`pIC50`) modeling, **chemical-series group cross-validation**, **applicability domain (`AD`) auditing**, **bootstrap descriptor stability**, **intra-series activity cliff analysis**, and **group-CV active-hit classification**. Grounded in medicinal chemistry reasoning around analog series structure, physicochemical properties (`clogP`, `TPSA`, H-bond counts), and out-of-series extrapolation risk.

## Scientific Focus & Key Takeaways

* **Preventing Analog Leakage via Group CV:** Holding out entire chemical series per fold tests true generalization to unseen chemotypes and highlights error inflation compared to optimistic random splits.
* **Applicability Domain & SAR Profiling:** Pairwise descriptor distances identify compounds near or beyond the 95th-percentile applicability domain, while series-level summaries and `clogP` vs. `pIC50` plots clarify potency trends across chemical series.
* **Feature Stability, Activity Cliffs & Hit Selection:** Bootstrap Lasso selection tracks descriptor consistency across resamples, intra-series pairwise comparisons isolate sharp potency shifts (`|Delta pIC50|`), and group-CV classification evaluates active-hit (`pIC50 >= 7.0`) precision, recall, and F1.

## Pipeline Modules

* `scripts/run_all.R` — Runs all SAR scripts sequentially with timing and error checks.
* `scripts/01_group_cv_sar_potency.R` — Multi-series SAR panel and chemical-series group CV for Ridge and Lasso `pIC50` models (`results/sar_compound_panel.csv`, `results/sar_group_cv_metrics.csv`, `results/sar_group_cv_rmse.png`).
* `scripts/02_applicability_domain_qc.R` — Standardized descriptor-space distance audit and 95th-percentile AD flag (`results/sar_applicability_domain.csv`, `results/sar_applicability_domain.png`).
* `scripts/03_series_sar_profiling.R` — Potency and physicochemical property summaries by chemical series (`results/sar_series_summary.csv`, `results/sar_pic50_by_series.png`, `results/sar_clogp_vs_pic50.png`).
* `scripts/04_group_vs_random_cv_leakage.R` — Direct comparison of series-grouped vs. random CV RMSE and R-squared (`results/sar_group_vs_random_cv.csv`, `results/sar_group_vs_random_cv.png`).
* `scripts/05_bootstrap_descriptor_stability.R` — Bootstrap Lasso selection frequency and non-zero coefficient estimates across 150 resamples (`results/sar_bootstrap_descriptor_stability.csv`, `results/sar_bootstrap_descriptor_stability.png`).
* `scripts/06_intra_series_activity_cliffs.R` — Within-series analog potency deltas and descriptor distances (`results/sar_top50_activity_cliffs.csv`, `results/sar_series_cliff_counts.csv`, `results/sar_activity_cliff_scatter.png`).
* `scripts/07_active_hit_classification_cv.R` — Group-CV active-hit (`pIC50 >= 7.0`) classification metrics (`results/sar_active_hit_classification.csv`, `results/sar_active_hit_metrics.png`).

## Methodological Safeguards & Caveats

* Cross-validation folds are grouped by `chem_series` so analogs from the same series do not straddle train and test partitions.
* Uses a structured multi-series synthetic medicinal chemistry benchmark to isolate and test group-CV, applicability-domain, and activity-cliff workflows without external assay noise.

## Reproducibility

    Rscript scripts/run_all.R
