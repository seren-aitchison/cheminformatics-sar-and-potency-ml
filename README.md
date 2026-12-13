# Cheminformatics SAR & Potency Modeling in R

[![Reproduce pipeline](https://github.com/seren-aitchison/cheminformatics-sar-and-potency-ml/actions/workflows/reproduce.yml/badge.svg)](https://github.com/seren-aitchison/cheminformatics-sar-and-potency-ml/actions/workflows/reproduce.yml)

Reproducible R pipeline for structure–activity relationship (`SAR`) potency (`pIC50`) modeling, **chemical-series group cross-validation**, **applicability domain (`AD`) distance auditing**, **series-level physicochemical profiling**, **group-CV vs. random-CV leakage comparison**, **bootstrap descriptor selection stability**, **intra-series activity cliff screening**, and **group-CV active-hit classification**.

## Scientific Focus & Key Takeaways

* **Preventing Analog Leakage via Group CV:** Holding out entire chemical series per fold tests generalization to unseen series and exposes error inflation when random splits mix analogs from the same series across train and test sets.
* **Applicability Domain & Series SAR Structure:** Pairwise descriptor distances flag compounds outside the 95th-percentile applicability domain, while series summaries and `clogP` vs. `pIC50` plots clarify potency and physicochemical trends across chemical series.
* **Descriptor Stability, Activity Cliffs & Hit Classification:** Bootstrap Lasso resampling tracks descriptor selection frequency, within-series pairwise comparisons isolate sharp potency shifts (`|Delta pIC50|`), and group-CV classification benchmarks active-hit (`pIC50 >= 7.0`) precision, recall, and F1.

## Pipeline Modules

* `scripts/run_all.R` — Runs all numbered SAR modules sequentially with timing and non-zero exit checks.
* `scripts/01_group_cv_sar_potency.R` — Generates a 12-series SAR panel and benchmarks Ridge and Lasso under chemical-series group CV (`results/sar_compound_panel.csv`, `results/sar_group_cv_metrics.csv`, `results/sar_group_cv_rmse.png`).
* `scripts/02_applicability_domain_qc.R` — Audits descriptor distances and flags compounds outside the 95th-percentile applicability domain (`results/sar_applicability_domain.csv`, `results/sar_applicability_domain.png`).
* `scripts/03_series_sar_profiling.R` — Summarizes potency and physicochemical descriptors (`clogP`, `TPSA`, H-bond counts) by chemical series (`results/sar_series_summary.csv`, `results/sar_pic50_by_series.png`, `results/sar_clogp_vs_pic50.png`).
* `scripts/04_group_vs_random_cv_leakage.R` — Compares out-of-fold RMSE and R-squared under series-grouped vs. random CV (`results/sar_group_vs_random_cv.csv`, `results/sar_group_vs_random_cv.png`).
* `scripts/05_bootstrap_descriptor_stability.R` — Estimates bootstrap Lasso selection frequency and mean non-zero coefficients across 150 resamples (`results/sar_bootstrap_descriptor_stability.csv`, `results/sar_bootstrap_descriptor_stability.png`).
* `scripts/06_intra_series_activity_cliffs.R` — Quantifies within-series analog potency shifts (`|Delta pIC50|`) against descriptor distance (`results/sar_top50_activity_cliffs.csv`, `results/sar_series_cliff_counts.csv`, `results/sar_activity_cliff_scatter.png`).
* `scripts/07_active_hit_classification_cv.R` — Evaluates out-of-fold active-hit (`pIC50 >= 7.0`) accuracy, precision, recall, and F1 under chemical-series group CV (`results/sar_active_hit_classification.csv`, `results/sar_active_hit_metrics.png`).

## Key Figures

![Group CV RMSE](results/sar_group_cv_rmse.png)
![Applicability Domain](results/sar_applicability_domain.png)
![Potency by Series](results/sar_pic50_by_series.png)
![clogP vs pIC50](results/sar_clogp_vs_pic50.png)
![Group vs Random CV](results/sar_group_vs_random_cv.png)
![Bootstrap Descriptor Stability](results/sar_bootstrap_descriptor_stability.png)
![Activity Cliff Scatter](results/sar_activity_cliff_scatter.png)
![Active Hit Metrics](results/sar_active_hit_metrics.png)

## Methodological Safeguards & Caveats

* Cross-validation folds are grouped by `chem_series` and descriptor scaling is fit inside training folds so analog leakage and test-set preprocessing leakage are avoided.
* Uses a structured multi-series medicinal chemistry simulation so group-CV leakage, applicability domain boundaries, and activity cliffs can be tested reproducibly.

## Reproducibility

    Rscript scripts/run_all.R

## Tests

`tests/testthat/` checks the claims in this README against the regenerated `results/`: models beat their baselines, error-rate and uncertainty summaries are valid, and summary tables agree with the detailed tables they come from. CI runs these tests after every full pipeline run.

    Rscript tests/run_tests.R

## Licence

Code is released under the [MIT Licence](LICENSE). To cite this repository, use [`CITATION.cff`](CITATION.cff).

Third-party datasets used or bundled by this project (for example R package datasets such as survival::lung or ISLR2::NCI60) remain under their original licences and are not covered by this licence.
