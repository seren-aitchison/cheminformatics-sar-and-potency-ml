# Cheminformatics SAR & Potency Modeling in R

Reproducible R pipeline for structure-activity relationship (`SAR`) potency (`pIC50`) modeling, **chemical-series group cross-validation**, **random-vs-group split leakage auditing**, **applicability domain (AD) distance checks**, **bootstrap descriptor stability**, **intra-series activity cliff analysis**, and **group-CV active-hit classification**.

## Pipeline Modules

* `scripts/run_all.R` — Runs all scripts sequentially with timing and error checks.
* `scripts/01_group_cv_sar_potency.R` — Generates a multi-series SAR panel and benchmarks Ridge and Lasso models under chemical-series group cross-validation (`results/sar_compound_panel.csv`, `results/sar_group_cv_metrics.csv`, `results/sar_group_cv_rmse.png`).
* `scripts/02_applicability_domain_qc.R` — Audits compound distances in standardized descriptor space to flag extrapolation candidates outside the 95th-percentile applicability domain (`results/sar_applicability_domain.csv`, `results/sar_applicability_domain.png`).
* `scripts/03_series_sar_profiling.R` — Summarizes potency and physicochemical descriptors by chemical series (`results/sar_series_summary.csv`, `results/sar_pic50_by_series.png`, `results/sar_clogp_vs_pic50.png`).
* `scripts/04_group_vs_random_cv_leakage.R` — Compares out-of-fold RMSE and R-squared under series-grouped vs. random cross-validation splits (`results/sar_group_vs_random_cv.csv`, `results/sar_group_vs_random_cv.png`).
* `scripts/05_bootstrap_descriptor_stability.R` — Estimates bootstrap selection frequency and mean non-zero coefficients across 150 resamples for Lasso descriptors (`results/sar_bootstrap_descriptor_stability.csv`, `results/sar_bootstrap_descriptor_stability.png`).
* `scripts/06_intra_series_activity_cliffs.R` — Evaluates within-series analog potency differences and descriptor distances to highlight sharp SAR activity shifts (`results/sar_top50_activity_cliffs.csv`, `results/sar_series_cliff_counts.csv`, `results/sar_activity_cliff_scatter.png`).
* `scripts/07_active_hit_classification_cv.R` — Evaluates out-of-fold active-hit classification (`pIC50 >= 7.0`) across accuracy, precision, recall, and F1 under chemical-series group CV (`results/sar_active_hit_classification.csv`, `results/sar_active_hit_metrics.png`).

## Key Figures

### Group Cross-Validation Potency Benchmark
![Group CV RMSE](results/sar_group_cv_rmse.png)

### Applicability Domain Distance Audit
![Applicability Domain](results/sar_applicability_domain.png)

### Series Potency & Lipophilicity SAR Profiles
![Potency by Series](results/sar_pic50_by_series.png)
![clogP vs pIC50](results/sar_clogp_vs_pic50.png)

### Group vs. Random CV Leakage Comparison
![Group vs Random CV](results/sar_group_vs_random_cv.png)

### Bootstrap Descriptor Stability & Intra-Series Activity Shifts
![Bootstrap Descriptor Stability](results/sar_bootstrap_descriptor_stability.png)
![Activity Cliff Scatter](results/sar_activity_cliff_scatter.png)

### Active-Hit Classification Under Group CV
![Active Hit Metrics](results/sar_active_hit_metrics.png)

## How to Run Locally

    Rscript scripts/run_all.R
