# Cheminformatics SAR & Potency Modeling in R

Reproducible R pipeline for structure–activity relationship (`SAR`) potency (`pIC50`) modeling, **chemical-series group cross-validation**, **random-vs-group split leakage auditing**, **applicability domain (`AD`) distance checks**, and **intra-series activity cliff analysis**.

## Scientific Focus & Key Takeaways

* **Preventing Analog Leakage via Group CV:** Holding out full chemical series per fold tests generalization to unseen series and contrasts out-of-fold error against optimistic random splits.
* **Applicability Domain & Activity Cliffs:** Pairwise descriptor distances flag extrapolation risk beyond the 95th-percentile applicability domain, while within-series pairwise comparisons isolate sharp potency jumps across close analogs.

## Pipeline Modules

* `scripts/run_all.R` — Runs all SAR scripts sequentially with timing and failure checks.
* `scripts/01_group_cv_sar_potency.R` — Generates a 12-series SAR panel and benchmarks Ridge and Lasso under chemical-series group CV (`results/sar_compound_panel.csv`, `results/sar_group_cv_metrics.csv`, `results/sar_group_cv_rmse.png`).
* `scripts/02_applicability_domain_qc.R` — Audits descriptor distances and flags compounds outside the 95th-percentile applicability domain (`results/sar_applicability_domain.csv`, `results/sar_applicability_domain.png`).
* `scripts/03_group_vs_random_cv_leakage.R` — Compares out-of-fold RMSE and R-squared under series-grouped vs. random CV (`results/sar_group_vs_random_cv.csv`, `results/sar_group_vs_random_cv.png`).
* `scripts/04_intra_series_activity_cliffs.R` — Quantifies within-series analog potency shifts (`|Delta pIC50|`) against descriptor distance (`results/sar_top50_activity_cliffs.csv`, `results/sar_activity_cliff_scatter.png`).

## Methodological Safeguards & Caveats

* Cross-validation folds are grouped by `chem_series` so analogs from the same series do not straddle train and test splits.
* Uses a structured multi-series medicinal chemistry simulation so group-CV leakage, applicability domain boundaries, and activity cliffs can be tested reproducibly.

## Reproducibility

    Rscript scripts/run_all.R
