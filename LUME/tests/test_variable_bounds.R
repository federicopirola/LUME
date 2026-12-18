section("RTruncNorm: stays inside the interval and matches the truncated moments, also far in the tail")
set.seed(301)
x <- RTruncNorm(rep(0, 1e5), 1, -1, 1)
expect_true(all(x >= -1 & x <= 1), "central truncation inside the interval")
expect_close(var(x), 1 - 2 * dnorm(1) / (pnorm(1) - pnorm(-1)), 0.01, "truncated variance matches the analytic value")
x <- RTruncNorm(rep(0, 1e5), 1, 10, Inf)
expect_true(all(x >= 10), "upper-tail truncation (interval 10 sd from the mean) inside the interval")
expect_close(mean(x), dnorm(10) / pnorm(10, lower.tail = FALSE), 0.01, "upper-tail truncated mean matches the analytic value")
x <- RTruncNorm(rep(20, 1e4), 0.5, 0.21, 1)
expect_true(all(x >= 0.21 & x <= 1), "interval far below the mean stays inside")

section("VariableBoundsSetup / StandardizeBounds validation and scaling")
vars <- c("fio2", "ph", "pain")
expect_true(is.null(VariableBoundsSetup(NULL, vars, 3L)), "no bounds -> NULL")
b <- VariableBoundsSetup(list(fio2 = c(0.21, 1), ph = c(6.5, NA)), vars, 3L)
expect_true(all(b["fio2", ] == c(0.21, 1)) && b["ph", 1] == 6.5 && is.infinite(b["ph", 2]) && all(is.infinite(b["pain", ])), "NA means open")
for (bad in list(list(zzz = c(0, 1)), list(pain = c(0, 1)), list(fio2 = c(1, 0)), list(fio2 = 1), list(c(0, 1)))) {
  expect_true(inherits(try(VariableBoundsSetup(bad, vars, 3L), silent = TRUE), "try-error"), "invalid variable_bounds rejected")
}
bs <- StandardizeBounds(b, c(0.5, 7.4, NA), c(0.2, 0.1, NA))
expect_close(bs["fio2", ], c((0.21 - 0.5) / 0.2, (1 - 0.5) / 0.2), 1e-12, "bounds mapped through the standardisation")
expect_close(bs["ph", 1], (6.5 - 7.4) / 0.1, 1e-12, "one-sided bound mapped, open side stays infinite")

section("Missing values of a bounded variable stay in range (all models), observed values untouched")
set.seed(303)
sim <- SimulateData(HomogeneousDBN(k = 3, max_parents = 1, coef_range = c(0.3, 1)), N = 30, T = 6)
d <- sim$data
d$X_1 <- 0.6 + 0.1 * d$X_1                              # a FiO2-like variable, true range well inside [0.21, 1]
bnd <- list(X_1 = c(0.21, 1))
d <- ApplyMCARMissingness(d, 0.25)
miss_X1 <- is.na(LongToDataArray(d)$D[, , 1])
bounds_ok <- function(fit, label, lo = 0.21, hi = 1) {
  v <- which(fit$variables == "X_1")
  sd1 <- fit$standardization$sd[v]; m1 <- fit$standardization$mean[v]
  x <- if (is.na(sd1)) fit$completed_data[, , v] else fit$completed_data[, , v] * sd1 + m1
  expect_true(all(x[miss_X1] >= lo - 1e-9 & x[miss_X1] <= hi + 1e-9), paste(label, ": imputed cells of the completed X_1 inside the range"))
  imp <- fit$missing$samples
  entries <- fit$missing$entries
  if (!is.null(imp)) {
    xi <- imp[, entries$variable == "X_1"]
    xi <- if (is.na(sd1)) xi else xi * sd1 + m1
    expect_true(all(xi >= lo - 1e-9 & xi <= hi + 1e-9), paste(label, ": every saved imputation inside range"))
  }
}
fit_b <- suppressWarnings(LUME_DBN(d, standardize = TRUE, epochs = 60, imputation_period = 5, variable_bounds = bnd, verbose_every = 0))
bounds_ok(fit_b, "DBN standardized")
expect_close(as.numeric(fit_b$variable_bounds["X_1", ]), c(0.21, 1), 1e-12, "fit$variable_bounds stores the original-scale range")
fit_n <- suppressWarnings(LUME_NH(d, standardize = FALSE, epochs = 60, imputation_period = 5, variable_bounds = bnd, verbose_every = 0))
bounds_ok(fit_n, "NH unstandardized")
fit_g <- suppressWarnings(LUME_GH(d, standardize = TRUE, epochs = 60, imputation_period = 5, variable_bounds = bnd, verbose_every = 0))
bounds_ok(fit_g, "GH")
# a tight range forces the constraint to bind: unconstrained fit would leave it
tight <- list(X_1 = c(0.60, 0.62))
fit_t <- suppressWarnings(LUME_DBN(d, standardize = TRUE, epochs = 60, imputation_period = 5, variable_bounds = tight, verbose_every = 0))
bounds_ok(fit_t, "DBN tight range", 0.60, 0.62)
obs <- !is.na(d$X_1)
raw <- LongToDataArray(d)$D[, , 1]
fit_o <- suppressWarnings(LUME_DBN(transform(d, X_1 = ifelse(is.na(X_1), NA, X_1)), standardize = TRUE, epochs = 10, imputation_period = 5,
                                   variable_bounds = tight, verbose_every = 0))
v1 <- fit_o$completed_data[, , 1] * fit_o$standardization$sd[1] + fit_o$standardization$mean[1]
expect_close(v1[!is.na(raw)], raw[!is.na(raw)], 1e-8, "observed values are kept even when outside the range")
w <- tryCatch(LUME_DBN(d, standardize = TRUE, epochs = 10, imputation_period = 5, variable_bounds = tight, verbose_every = 0), warning = function(w) conditionMessage(w))
expect_true(is.character(w) && grepl("outside its plausible range", w), "warning for observed values outside the range")

section("PredictLUME: inferred values respect the fit's bounds (and an override)")
newd <- d[d$Sample_Id <= 5, ]; newd$X_1[newd$Time %in% c(2, 3)] <- NA
pr <- PredictLUME(fit_b, newd)
s1 <- pr$summary[pr$summary$variable == "X_1", ]
expect_true(all(pr$draws[, pr$entries$variable == "X_1"] >= 0.21 - 1e-9 & pr$draws[, pr$entries$variable == "X_1"] <= 1 + 1e-9), "all draws inside the trained range")
expect_true(all(s1$lower >= 0.21 - 1e-9 & s1$upper <= 1 + 1e-9), "credible intervals inside the range")
pr2 <- suppressWarnings(PredictLUME(fit_b, newd, variable_bounds = list(X_1 = c(0.55, 0.65))))
x2 <- pr2$draws[, pr2$entries$variable == "X_1"]
expect_true(all(x2 >= 0.55 - 1e-9 & x2 <= 0.65 + 1e-9), "override range honoured")
