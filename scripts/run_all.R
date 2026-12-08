pipeline_scripts <- c(
  "scripts/01_group_cv_sar_potency.R",
  "scripts/02_applicability_domain_qc.R",
  "scripts/03_group_vs_random_cv_leakage.R",
  "scripts/04_intra_series_activity_cliffs.R"
)

for (scr in pipeline_scripts) {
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
