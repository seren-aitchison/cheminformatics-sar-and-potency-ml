pipeline_scripts <- c(
  "scripts/01_group_cv_sar_potency.R",
  "scripts/02_applicability_domain_qc.R",
  "scripts/03_series_sar_profiling.R",
  "scripts/04_group_vs_random_cv_leakage.R",
  "scripts/05_bootstrap_descriptor_stability.R",
  "scripts/06_intra_series_activity_cliffs.R",
  "scripts/07_active_hit_classification_cv.R",
  "scripts/08_ad_error_and_series_generalization_audit.R"
)

for (scr in pipeline_scripts) {
  if (!file.exists(scr)) next
  message("=== Running: ", scr, " ===")
  t0 <- proc.time()
  status <- system2("Rscript", args = scr)
  elapsed <- (proc.time() - t0)[["elapsed"]]
  if (!identical(status, 0L)) {
    stop("Pipeline failed on script: ", scr, " (exit status ", status, ")", call. = FALSE)
  }
  message(sprintf("Completed %s in %.2fs\n", scr, elapsed))
}

message("All cheminformatics SAR pipeline scripts completed successfully.")
