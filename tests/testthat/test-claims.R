test_that("group-CV models beat the training-mean baseline on unseen chemical series", {
  d <- read_result("sar_group_cv_metrics.csv")
  base <- row_where(d, "model", "Baseline")
  models <- d[!grepl("Baseline", d$model), ]
  expect_true(all(models$oof_rmse < base$oof_rmse))
  expect_true(all(models$oof_r2 > 0))
  expect_true(all(d$group_folds <= d$n_chemical_series))
})

test_that("random CV is no less optimistic than series-grouped CV", {
  d <- read_result("sar_group_vs_random_cv.csv")
  for (m in unique(d$model)) {
    g <- d$oof_rmse[d$model == m & grepl("^Group", d$split_strategy)]
    r <- d$oof_rmse[d$model == m & grepl("^Random", d$split_strategy)]
    expect_gte(g, r - 0.01, label = m)
  }
})

test_that("hit classifiers beat the majority-class baseline", {
  d <- read_result("sar_active_hit_classification.csv")
  base <- row_where(d, "model", "Majority")
  models <- d[!grepl("Majority", d$model), ]
  expect_true(all(models$accuracy > base$accuracy))
  expect_true(all(models$f1_score > base$f1_score))
  expect_unit_interval(c(d$accuracy, d$precision, d$recall, d$f1_score))
})

test_that("activity cliffs are within-series pairs with correct potency gaps", {
  d <- read_result("sar_top50_activity_cliffs.csv")
  panel <- read_result("sar_compound_panel.csv")
  series_of <- stats::setNames(panel$chem_series, panel$compound_id)
  expect_identical(unname(series_of[d$compound_a]), d$chem_series)
  expect_identical(unname(series_of[d$compound_b]), d$chem_series)
  expect_lte(max(abs(d$delta_pic50 - abs(d$pic50_a - d$pic50_b))), 0.002)
})

test_that("applicability domain flags the most distant ~5% of compounds", {
  d <- read_result("sar_applicability_domain.csv")
  outside <- grepl("Outside", d$ad_flag)
  expect_gt(mean(outside), 0.02)
  expect_lt(mean(outside), 0.10)
  expect_gte(min(d$mean_descriptor_dist[outside]), max(d$mean_descriptor_dist[!outside]))
})

test_that("bootstrap selection frequencies are valid proportions of 150 resamples", {
  d <- read_result("sar_bootstrap_descriptor_stability.csv")
  expect_unit_interval(d$selection_freq)
  expect_lte(max(abs(d$selection_freq - d$n_selected / 150)), 1e-3)
})
