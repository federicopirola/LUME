section("Calibration of the missing-value credible intervals (default missing_prior_var)")
# The previous tests only checked that SOME reasonable coverage was reached on one run; that let a
# systematically-too-tight default (missing_prior_var = 1) slip through
# undetected, biasing every missing-value credible interval towards ~85% actual coverage instead of 95%,
# essentially independently of sample size. This test checks calibration explicitly, on data large enough
# that Monte Carlo noise in the coverage estimate itself is small, and would fail again if the default
# regressed back to being too tight (or too loose).
set.seed(61)
sim <- SimulateData(HomogeneousDBN(k = 6, max_parents = 3, coef_range = c(0.3, 1)), N = 200, T = 15)
dat <- ApplyMCARMissingness(sim$data, 0.1)
vars <- setdiff(names(dat), c("Sample_Id", "Time"))
# Truth must be compared on the SAME (standardised) scale the model is fitted on.
true_std <- sim$data
for (v in vars) true_std[[v]] <- (sim$data[[v]] - mean(dat[[v]], na.rm = TRUE)) / sd(dat[[v]], na.rm = TRUE)

fit <- LUME_DBN(dat, epochs = 6000, standardize = TRUE, verbose_every = 0)  # default missing_prior_var
cov <- MissingValueCoverage(fit, true_std)
expect_true(nrow(cov$details) > 500, "enough missing entries for the coverage estimate to be informative")
expect_true(cov$coverage > 0.9, sprintf("default missing_prior_var reaches at least 90%% coverage of the nominal 95%% intervals (got %.3f)", cov$coverage))
expect_true(cov$coverage < 0.99, sprintf("coverage is not implausibly high either, i.e. intervals are not absurdly wide (got %.3f)", cov$coverage))
expect_true(cov$rmse < 5, sprintf("no catastrophic divergence (RMSE stays small, got %.2f)", cov$rmse))

# A prior that is too tight (as the previous default was) measurably under-covers; this is the regression
# the test above guards against - demonstrated here directly for documentation purposes.
fit_tight <- LUME_DBN(dat, epochs = 6000, standardize = TRUE, missing_prior_var = 1, verbose_every = 0)
cov_tight <- MissingValueCoverage(fit_tight, true_std)
expect_true(cov_tight$coverage < cov$coverage - 0.03,
            sprintf("a too-tight prior (var = 1) under-covers relative to the default (var = 10): %.3f vs %.3f", cov_tight$coverage, cov$coverage))
