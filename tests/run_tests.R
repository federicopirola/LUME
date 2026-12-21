# Run all tests:  Rscript LUME/tests/run_tests.R
.tests_dir <- local({
  m <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(m)) dirname(normalizePath(m[1])) else normalizePath("LUME/tests")
})
source(file.path(.tests_dir, "..", "load_all.R"))
source(file.path(.tests_dir, "helpers.R"))
files <- c("test_proposals.R", "test_group_allocation.R", "test_allocation_options.R",
           "test_missing_fcd.R", "test_exact_posterior.R", "test_coupled_exact_posterior.R", "test_expert_prior.R", "test_static_grouping.R", "test_ordinal.R", "test_missing_prior_calibration.R", "test_mu_gibbs_step.R", "test_scenario_summaries.R", "test_end_to_end.R", "test_outputs_and_plots.R", "test_restricted_times.R", "test_fixed_structure_thresholds.R", "test_standardization_output.R", "test_predict.R", "test_variable_bounds.R", "test_interventions.R", "test_mar.R", "test_changepoint_settings.R")
only <- commandArgs(TRUE)
if (length(only)) files <- intersect(files, only)
for (f in files) source(file.path(.tests_dir, f), local = TRUE)
quit(status = if (test_summary()) 0 else 1)
