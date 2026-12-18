section("Scenario-conditional coefficient summaries: ScenarioInfo / CoefficientSamplesByScenario")
err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

# --- GH-style: label-switching-aware canonicalisation and beta-row permutation, exact by construction --------
# 4 hand-built iterations, 3 samples, allocation vectors:
#   iter1 (1,1,2) and iter4 (1,1,2): same partition, same raw labels
#   iter2 (2,2,1): SAME partition as iter1/iter4, but raw labels swapped
#   iter3 (1,2,2): a genuinely DIFFERENT partition
# beta[[r]][h, ] holds the RAW label h's coefficients; canonical group A = {sample1, sample2}, group B = {sample3}.
beta1 <- matrix(c(10, 0.10, 0.20,  50, 0.50, 0.60), 2, 3, byrow = TRUE)   # raw label 1 = A, raw label 2 = B
beta2 <- matrix(c(51, 0.51, 0.61,  12, 0.12, 0.22), 2, 3, byrow = TRUE)   # raw label 1 = B, raw label 2 = A (swapped)
beta3 <- matrix(c(999, 9, 9,      888, 8, 8),      2, 3, byrow = TRUE)   # unrelated partition
beta4 <- matrix(c(14, 0.14, 0.24,  54, 0.54, 0.64), 2, 3, byrow = TRUE)   # raw label 1 = A, raw label 2 = B

fit_gh <- structure(list(
  model = "GH", variables = c("x1", "x2"), epochs = 4L, static = NULL,
  allocation = rbind(c(1, 1, 2), c(2, 2, 1), c(1, 2, 2), c(1, 1, 2)),
  posterior = list(y = list(beta = list(beta1, beta2, beta3, beta4)))
), class = "lume_fit")

res <- CoefficientSamplesByScenario(fit_gh, "y", burn_in = 0, thin = 1, min_probability = 0)
expect_true(length(res) == 2, "two distinct partitions (up to relabelling) are recovered as two scenarios")
expect_close(res[[1]]$probability, 0.75, 1e-12, "majority scenario (3 of 4 iterations) has probability 0.75")
expect_close(res[[2]]$probability, 0.25, 1e-12, "minority scenario (1 of 4 iterations) has probability 0.25")
expect_close(res[[1]]$beta[[1]][, "1"], c(10, 12, 14), 1e-12,
            "canonical group A intercept stacks correctly across iterations with swapped raw labels (iter1, iter2, iter4)")
expect_close(res[[1]]$beta[[2]][, "1"], c(50, 51, 54), 1e-12,
            "canonical group B intercept stacks correctly across iterations with swapped raw labels")
expect_close(res[[1]]$beta[[1]][, "x1"], c(0.10, 0.12, 0.14), 1e-12, "a non-intercept covariate permutes correctly too")
expect_true(identical(colnames(res[[1]]$beta[[1]]), c("1", "x1", "x2")), "coefficient matrices are named 1/x1/x2")
expect_close(res[[2]]$beta[[1]][, "1"], 999, 1e-12, "the minority (single-iteration) scenario recovers its own beta unpermuted")
expect_close(res[[2]]$beta[[2]][, "1"], 888, 1e-12, "the minority scenario's second group likewise")
expect_true(is.null(res[[1]]$groups) && is.null(res[[2]]$groups), "plain GH scenarios have no per-group description (no legend)")

res_top1 <- CoefficientSamplesByScenario(fit_gh, "y", burn_in = 0, thin = 1, min_probability = 0, top = 1)
expect_true(length(res_top1) == 1, "`top` caps the number of returned scenarios")
res_strict <- CoefficientSamplesByScenario(fit_gh, "y", burn_in = 0, thin = 1, min_probability = 0.5)
expect_true(length(res_strict) == 1, "`min_probability` drops scenarios below the threshold (0.25 < 0.5)")

# --- NH-style: changepoint-set scenarios, no label-switching (segments are already ordered) --------------------
fit_nh <- structure(list(
  model = "NH", variables = "x1", epochs = 4L, static = NULL, allocation = NULL, times = 0:8,
  posterior = list(y = list(
    changepoints = list(c(3, 6), c(3, 6), 4, integer(0)),
    beta = list(matrix(c(1, 10, 2, 20, 3, 30), 3, 2, byrow = TRUE),
                matrix(c(1.1, 10.1, 2.1, 20.1, 3.1, 30.1), 3, 2, byrow = TRUE),
                matrix(c(9, 90, 8, 80), 2, 2, byrow = TRUE),
                matrix(c(5, 50), 1, 2, byrow = TRUE))
  ))
), class = "lume_fit")

res_nh <- CoefficientSamplesByScenario(fit_nh, "y", burn_in = 0, thin = 1, min_probability = 0)
expect_true(length(res_nh) == 3, "three distinct changepoint configurations are recovered")
expect_close(res_nh[[1]]$probability, 0.5, 1e-12, "the dominant scenario (2 of 4 matching iterations) has probability 0.5")
expect_true(grepl("3, 6", res_nh[[1]]$configuration), "the dominant scenario is labelled by its changepoints")
expect_close(res_nh[[1]]$beta[[1]][, "1"], c(1, 1.1), 1e-12, "segment 1 intercept stacks across the two matching iterations, in order")
expect_close(res_nh[[1]]$beta[[3]][, "1"], c(3, 3.1), 1e-12, "segment 3 intercept stacks across the two matching iterations, in order")
by_label <- setNames(res_nh, sapply(res_nh, `[[`, "configuration"))
expect_close(by_label[["no changepoints"]]$beta[[1]][, "1"], 5, 1e-12, "the single-segment scenario recovers its own beta")
expect_close(by_label[["changepoints at 4"]]$beta[[1]][, "1"], 9, 1e-12, "the other minority scenario recovers its own beta")
expect_true(identical(res_nh[[1]]$groups, c("t 1-2", "t 3-5", "t 6-8")),
            "NH groups are labelled by the exact time range each segment covers (changepoints 3,6 over times 0:8)")
expect_true(identical(by_label[["no changepoints"]]$groups, "t 1-8"), "a single segment covers the whole time range")
expect_true(identical(by_label[["changepoints at 4"]]$groups, c("t 1-3", "t 4-8")), "a different changepoint set gives different time ranges")

# --- continuous static grouping: threshold-set scenarios, groups described by value ranges ---------------------
fit_cont <- structure(list(
  model = "GH", variables = "x1", epochs = 2L, allocation = NULL,
  static = list(kind = "continuous", variables = "z", thresholds = list(c(5, 8), c(5, 8))),
  posterior = list(y = list(beta = list(matrix(c(1, 10, 2, 20, 3, 30), 3, 2, byrow = TRUE),
                                        matrix(c(1, 10, 2, 20, 3, 30), 3, 2, byrow = TRUE))))
), class = "lume_fit")
res_cont <- CoefficientSamplesByScenario(fit_cont, "y", burn_in = 0, thin = 1, min_probability = 0)
expect_true(length(res_cont) == 1, "a single recurring threshold set is a single scenario")
expect_true(identical(res_cont[[1]]$groups, c("z <= 5", "5 < z <= 8", "z > 8")),
            "continuous grouping's groups are labelled by the static variable's value range")

# --- discrete static grouping: partition scenarios, groups described by member profiles, label-switching-aware -
# 4 samples in 3 profiles (unit_of_sample: samples 1,2 -> profile 1 "A", sample 3 -> profile 2 "B",
# sample 4 -> profile 3 "C"). Two iterations with the SAME partition (profiles A,B together; C alone) but
# swapped raw labels, exactly as in the plain-GH test above, but now with profile identities attached.
fit_disc <- structure(list(
  model = "GH", variables = "x1", epochs = 2L,
  static = list(kind = "discrete", unit_of_sample = c(1L, 1L, 2L, 3L), units = data.frame(x = c("A", "B", "C"))),
  allocation = rbind(c(1, 1, 1, 2), c(2, 2, 2, 1)),
  posterior = list(y = list(beta = list(matrix(c(10, 1, 20, 2), 2, 2, byrow = TRUE),
                                        matrix(c(21, 2.1, 11, 1.1), 2, 2, byrow = TRUE))))
), class = "lume_fit")
res_disc <- CoefficientSamplesByScenario(fit_disc, "y", burn_in = 0, thin = 1, min_probability = 0)
expect_true(length(res_disc) == 1, "the same partition under swapped raw labels is a single scenario")
expect_true(identical(res_disc[[1]]$groups, c("A, B", "C")), "discrete grouping's groups are labelled by member profiles")
expect_close(res_disc[[1]]$beta[[1]][, "1"], c(10, 11), 1e-12, "canonical group {A,B}'s intercept stacks correctly despite the raw-label swap")
expect_close(res_disc[[1]]$beta[[2]][, "1"], c(20, 21), 1e-12, "canonical group {C}'s intercept stacks correctly despite the raw-label swap")

# --- not applicable to a fit with a single fixed structure (no changepoints, thresholds or groups) -------------
fit_dbn <- list(model = "DBN", epochs = 2L, static = NULL, allocation = NULL)
expect_true(err(CoefficientSamplesByScenario(fit_dbn, "y")), "CoefficientSamplesByScenario errors on a fit with one fixed structure")

# --- end-to-end smoke tests on real fits: NH (changepoints) and GH_static continuous (thresholds) --------------
section("Scenario-conditional summaries on real fits (smoke test) and PlotCoefficientPosteriorsByScenario")
set.seed(9)
sim <- SimulateData(NonHomogeneousDBN(k = 4, changepoints = EquallySpacedChangepoints(20, 1), epsilon = 0.8, max_parents = 2, normalise = FALSE), N = 12, T = 20)
fit <- LUME_NH(sim$data, epochs = 1500, standardize = TRUE, verbose_every = 0)
scen <- CoefficientSamplesByScenario(fit, fit$variables[1], burn_in = 0.5, thin = 5)
probs <- sapply(scen, `[[`, "probability")
expect_true(length(scen) >= 1 && all(probs > 0) && all(probs <= 1) && sum(probs) <= 1 + 1e-9,
            "NH: returned scenarios have valid, non-increasing-by-construction probabilities")
expect_true(!is.unsorted(rev(probs)), "NH: scenarios are ordered by decreasing posterior probability")
expect_true(all(sapply(scen, function(s) length(s$groups) == length(s$beta) && all(grepl("^t ", s$groups)))),
            "NH: real fit's scenarios carry one time-range group label per segment")
pdf(NULL)
expect_true(!inherits(try(PlotCoefficientPosteriorsByScenario(fit, fit$variables[1]), silent = TRUE), "try-error"),
            "PlotCoefficientPosteriorsByScenario runs without error on a real NH fit (scenario = 1 default)")
for (i in seq_along(scen)) {
  expect_true(!inherits(try(PlotCoefficientPosteriorsByScenario(fit, fit$variables[1], ncols = 2, scenario = i), silent = TRUE), "try-error"),
              sprintf("PlotCoefficientPosteriorsByScenario runs without error for scenario = %d with ncols = 2", i))
}
expect_true(err(PlotCoefficientPosteriorsByScenario(fit, fit$variables[1], scenario = length(scen) + 1L)),
            "PlotCoefficientPosteriorsByScenario errors when `scenario` is out of range")
ret <- PlotCoefficientPosteriorsByScenario(fit, fit$variables[1])
expect_true(is.list(ret) && all(vapply(ret, function(m) is.matrix(m) && ncol(m) == 4, logical(1))),
            "the invisible return value is one mean/CI summary matrix per shown covariate, for the selected scenario alone")

# Regression test: the bottom-legend overlay changes fig/mar/new via its own par() call: without restoring the
# FULL previous state (not just mfrow/oma), that leaks into whatever is plotted next on the same device - e.g.
# mar left at all-zero, cramping every subsequent plot's axis labels against the panel edges (reported by the
# user: "the first time it works perfectly, the second time it creates blocks with unreadable axis labels").
mar_before <- par("mar"); fig_before <- par("fig"); new_before <- par("new")
PlotCoefficientPosteriorsByScenario(fit, fit$variables[1], scenario = 1)
PlotCoefficientPosteriorsByScenario(fit, fit$variables[1], scenario = length(scen))
expect_true(identical(par("mar"), mar_before) && identical(par("fig"), fig_before) && identical(par("new"), new_before),
            "par(mar/fig/new) are fully restored after the call, so a second call on the same device is unaffected by the first")

# Regression test: mar must be set EXPLICITLY inside the function (not inherited from whatever the device
# already had), so the panels and title are laid out correctly even if the device's ambient state is already
# corrupted - e.g. left over from an old pre-fix call in a persistent session, which is exactly how the user hit
# this the first time (reported as touching panels and an overlapping title on a real 5-6-group fit). Can only
# check this indirectly (no image-diffing here): it must run without error under a corrupted ambient mar, and
# on.exit must still restore exactly that (corrupted) ambient value afterward - i.e. the fix does not leave its
# own internal, sane mar permanently active either; it only uses it while rendering.
par(mar = c(0, 0, 0, 0))
expect_true(!inherits(try(PlotCoefficientPosteriorsByScenario(fit, fit$variables[1], scenario = 1), silent = TRUE), "try-error"),
            "PlotCoefficientPosteriorsByScenario runs without error even when the ambient mar is already corrupted")
expect_true(identical(par("mar"), c(0, 0, 0, 0)),
            "and still restores the (corrupted) ambient mar afterward, rather than leaving its own internal default active")
dev.off()

# Regression test: a legend with MORE than legend_ncol (4) groups wraps to several rows - this is exactly the
# code path that had the row-centering bug (a 5-group legend split 4+1, second row previously left flush with
# the block's left edge instead of centered on its own) and the "y lands inside the panels, not the bottom
# strip" bug (a plain fig = c(0,1,0,1) spans the whole device, not just the reserved oma strip). None of the
# small (2-3 group) fits elsewhere in this file exercise H > 4, so this fit is deliberately sized to trigger it.
set.seed(20)
grp5 <- SimulateStaticGrouping(N = 60, type = "continuous", n_groups = 5, range = c(0, 50), digits = 0, name = "z5")
sim5 <- SimulateData(GroupHeterogeneousDBN(k = 3, n_groups = 5, epsilon = 1, max_parents = 2), N = 60, T = 6, allocation = grp5$allocation)
fit5 <- LUME_GH_static(sim5$data, grp5$static, "z5", "continuous", epochs = 1500, standardize = TRUE, verbose_every = 0,
                       max_thresholds = 6, min_group_size = 3)
scen5 <- CoefficientSamplesByScenario(fit5, fit5$variables[1], burn_in = 0.5, thin = 5)
pdf(NULL)
for (i in seq_along(scen5)) {
  expect_true(!inherits(try(PlotCoefficientPosteriorsByScenario(fit5, fit5$variables[1], scenario = i), silent = TRUE), "try-error"),
              sprintf("PlotCoefficientPosteriorsByScenario runs without error for a multi-row legend (scenario %d, H = %d)", i, length(scen5[[i]]$beta)))
}
dev.off()

set.seed(10)
grp <- SimulateStaticGrouping(N = 40, type = "continuous", n_groups = 2, range = c(0, 10), digits = 1, name = "z")
sim2 <- SimulateData(GroupHeterogeneousDBN(k = 3, n_groups = 2, epsilon = 1, max_parents = 2), N = 40, T = 6, allocation = grp$allocation)
fit2 <- LUME_GH_static(sim2$data, grp$static, "z", "continuous", epochs = 1000, standardize = TRUE, verbose_every = 0)
scen2 <- CoefficientSamplesByScenario(fit2, fit2$variables[1], burn_in = 0.5, thin = 5)
expect_true(all(sapply(scen2, function(s) grepl("threshold", s$configuration))),
            "continuous static grouping: scenario labels describe the threshold set")
expect_true(all(sapply(scen2, function(s) length(s$groups) == length(s$beta) && all(grepl("z", s$groups)))),
            "continuous static grouping: real fit's scenarios carry one value-range group label per interval")
pdf(NULL)
expect_true(!inherits(try(PlotCoefficientPosteriorsByScenario(fit2, fit2$variables[1]), silent = TRUE), "try-error"),
            "PlotCoefficientPosteriorsByScenario runs without error on a real GH_static (continuous) fit")
dev.off()

set.seed(11)
grp3 <- SimulateStaticGrouping(30, "discrete", n_groups = 2, n_levels = 4)
sim3 <- SimulateData(GroupHeterogeneousDBN(k = 3, n_groups = 2, epsilon = 1, max_parents = 2), N = 30, T = 6, allocation = grp3$allocation)
fit3 <- LUME_GH_static(sim3$data, grp3$static, "static", "discrete", epochs = 1000, standardize = TRUE, verbose_every = 0)
scen3 <- CoefficientSamplesByScenario(fit3, fit3$variables[1], burn_in = 0.5, thin = 5)
expect_true(all(sapply(scen3, function(s) grepl("partition", s$configuration))),
            "discrete static grouping: scenario labels describe the (relabelled) partition")
expect_true(all(sapply(scen3, function(s) length(s$groups) == length(s$beta))),
            "discrete static grouping: real fit's scenarios carry one member-profile group label per group")
expect_true(!inherits(try(CoefficientSamplesByScenario(fit3, fit3$variables[1], burn_in = 0.5, thin = 5, min_probability = 0)[[1]], silent = TRUE), "try-error"),
            "discrete static grouping: the most frequent partition-up-to-relabelling is retrievable")

fit4 <- LUME_GH(sim3$data, epochs = 1000, standardize = TRUE, init_allocation = "random", verbose_every = 0)
scen4 <- CoefficientSamplesByScenario(fit4, fit4$variables[1], burn_in = 0.5, thin = 5)
expect_true(all(sapply(scen4, function(s) is.null(s$groups))), "plain GH: real fit's scenarios have no per-group description (no legend)")
expect_true(all(sapply(scen4, function(s) grepl("partition", s$configuration))),
            "plain GH: scenario labels describe the (relabelled) partition")
