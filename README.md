# Cheminformatics SAR & Potency Modeling in R

Reproducible R workflow for structure-activity (`pIC50`) potency modeling using **chemical-series group cross-validation** to prevent analog leakage and **descriptor-space applicability domain (AD)** distance checks.

## Pipeline Modules

* `scripts/run_all.R` — Runs all scripts sequentially with timing and error checks.
* `scripts/01_group_cv_sar_potency.R` — Generates a multi-series SAR descriptor and `pIC50` dataset and benchmarks Ridge and Lasso models under chemical-series group cross-validation (`results/sar_compound_panel.csv`, `results/sar_group_cv_metrics.csv`, `results/sar_group_cv_rmse.png`).
* `scripts/02_applicability_domain_qc.R` — Audits compound distances in standardized descriptor space to flag extrapolation candidates outside the 95th-percentile applicability domain (`results/sar_applicability_domain.csv`, `results/sar_applicability_domain.png`).

## Key Figures

### Group Cross-Validation Potency Benchmark
![Group CV RMSE](results/sar_group_cv_rmse.png)

### Applicability Domain Distance Audit
![Applicability Domain](results/sar_applicability_domain.png)

## How to Run Locally

    Rscript scripts/run_all.R
