section("Static grouping (LUME_GH_static): statistics, prior, threshold moves, recovery")
set.seed(41)
key <- function(x) if (length(x) == 0) "none" else paste(sort(x), collapse = ",")

# --- unit statistics with a sample -> unit map equal the aggregated per-sample statistics ---------------
k <- 3; N <- 9; T <- 5
D <- array(rnorm(N * (T + 1) * k), c(N, T + 1, k))
uos <- c(1, 2, 2, 3, 1, 3, 3, 2, 4)
us_u <- UnitSufficientStats(D, "subject", uos)
us_s <- UnitSufficientStats(D, "subject")
agg_u <- AggregateStats(us_u, seq_len(4)); agg_s <- AggregateStats(us_s, uos)
expect_close(agg_u$ZZ, agg_s$ZZ, 1e-10, "unit statistics with a unit map = per-sample statistics summed over the units")
expect_close(agg_u$n, agg_s$n, 0, "transition counts agree")

# --- preparation of the static grouping and its prior ------------------------------------------------------
samples <- 1:6
spec <- list(static = data.frame(Sample_Id = 6:1, z = c(30, 26, 26, 28, 24.5, 32)), variables = "z", type = "continuous",
             sample_id = "Sample_Id", bounds = NULL, threshold_prior = "exponential", lambda_threshold = 0.5,
             rho_threshold = NULL, max_thresholds = 3, min_group_size = 1)
sg <- PrepareStaticGrouping(spec, samples)     # values by sample 1..6: 32, 24.5, 28, 26, 26, 30
expect_close(sg$values, c(24.5, 26, 28, 30, 32), 0, "distinct values are the units")
expect_true(identical(sg$unit_of_sample, c(5L, 1L, 3L, 2L, 2L, 4L)), "samples are mapped to the rank of their value (rows are matched by sample id)")
gaps <- c(1.5, 2, 2, 2)
expect_close(sg$log_odds[sg$positions], log(expm1(0.5 * gaps)), 1e-12, "exponential prior: log-odds log(exp(lambda gap) - 1) from the distances to the next value")
expect_true(identical(sg$positions, 2:5), "the largest observed value is not a candidate")
spec2 <- spec; spec2$threshold_prior <- "geometric"; spec2$rho_threshold <- 0.2
expect_close(PrepareStaticGrouping(spec2, samples)$log_odds[2:5], rep(log(0.25), 4), 1e-12, "geometric prior: constant log-odds log(rho / (1 - rho))")
spec3 <- spec; spec3$bounds <- c(25, 29)
expect_true(identical(PrepareStaticGrouping(spec3, samples)$positions, 3:4), "only observed values in [L, U) are candidate thresholds")
expect_close(PrepareStaticGrouping(spec3, samples)$log_odds[3:4], log(expm1(0.5 * c(2, 1))), 1e-12, "the last gap is clipped at the upper bound")
err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
bad <- spec; bad$static$z[2] <- NA
expect_true(err(PrepareStaticGrouping(bad, samples)), "missing static values are an error")
bad <- spec; bad$static <- bad$static[-1, ]
expect_true(err(PrepareStaticGrouping(bad, samples)), "a sample without a static row is an error")
bad <- spec; bad$variables <- c("z", "z")
expect_true(err(PrepareStaticGrouping(bad, samples)), "a continuous grouping needs exactly one variable")
dsp <- list(static = data.frame(Sample_Id = 1:6, a = c("x", "y", "x", "y", "x", "x"), b = c(1, 1, 2, 1, 2, 1)),
            variables = c("a", "b"), type = "discrete", sample_id = "Sample_Id")
sd <- PrepareStaticGrouping(dsp, 1:6)
expect_true(identical(sd$unit_of_sample, c(1L, 2L, 3L, 2L, 3L, 1L)) && sd$n_units == 3, "discrete profiles are the observed combinations of levels")

# --- minimum group size ------------------------------------------------------------------------------------------
spec_m <- spec; spec_m$min_group_size <- 2                       # value counts: 24.5:1, 26:2, 28:1, 30:1, 32:1
sg_m <- PrepareStaticGrouping(spec_m, samples)
expect_true(identical(sg_m$positions, 3:4), "candidates leaving fewer than min_group_size samples on one side are removed")
expect_true(LogThresholdPrior(3L, sg_m) > -Inf && LogThresholdPrior(c(3L, 4L), sg_m) == -Inf && LogThresholdPrior(c(3L, 5L), sg_m) == -Inf,
            "a partition with a group below min_group_size has prior probability zero")
spec_m$min_group_size <- 4
expect_true(err(PrepareStaticGrouping(spec_m, samples)), "an impossible min_group_size is an error")

# --- threshold proposals with restricted positions and the Bernoulli-odds prior -------------------------------
M <- 7; positions <- c(2L, 3L, 5L, 6L, 7L); C <- 3
lo <- c(NA, 0.4, -0.7, NA, 0.1, 1.0, -0.3)
sets <- unlist(lapply(0:C, function(m) if (m == 0) list(integer(0)) else combn(positions, m, simplify = FALSE)), recursive = FALSE)
exact_q <- function(cp, star) {
  n <- length(cp); avail <- ChangepointMoveAvailability(n, length(positions), C); Mv <- sum(avail); if (Mv == 0) return(0)
  q <- 0
  if (avail["birth"]) { free <- setdiff(positions, cp); for (x in free) if (key(c(cp, x)) == key(star)) q <- q + 1 / Mv / length(free) }
  if (avail["death"]) for (x in cp) if (key(setdiff(cp, x)) == key(star)) q <- q + 1 / Mv / n
  if (avail["reallocate"]) for (j in seq_len(n)) {
    left <- if (j > 1) cp[j - 1] else 1; right <- if (j < n) cp[j + 1] else M + 1
    free <- if (right - left < 2) integer(0) else setdiff(intersect((left + 1):(right - 1), positions), cp[j])
    for (x in free) if (key(c(cp[-j], x)) == key(star)) q <- q + 1 / Mv / n / length(free)
  }
  q
}
worst <- 0; inside <- TRUE
for (cp in sets) for (rep in 1:20) {
  pr <- ProposeChangepoints(cp, M, C, positions)
  if (is.null(pr)) next
  inside <- inside && all(pr$changepoints %in% positions)
  worst <- max(worst, abs(log(exact_q(pr$changepoints, cp)) - log(exact_q(cp, pr$changepoints)) - pr$log_hr))
}
expect_true(inside, "proposed thresholds stay on the candidate positions")
expect_true(worst < 1e-10, sprintf("Hastings ratio with restricted positions is exact (max err %.2g)", worst))
logL <- setNames(rnorm(length(sets)), sapply(sets, key))
sgm <- list(log_odds = lo, max_thresholds = C)
target <- function(cp) LogThresholdPrior(cp, sgm) + logL[[key(cp)]]
ex <- exp(sapply(sets, target)); ex <- ex / sum(ex); names(ex) <- names(logL)
cp <- integer(0); counts <- setNames(numeric(length(sets)), names(logL))
for (it in 1:200000) {
  pr <- ProposeChangepoints(cp, M, C, positions)
  if (!is.null(pr) && log(runif(1)) < target(pr$changepoints) - target(cp) + pr$log_hr) cp <- pr$changepoints
  counts[key(cp)] <- counts[key(cp)] + 1
}
tv <- 0.5 * sum(abs(counts / sum(counts) - ex))
expect_true(tv < 0.01, sprintf("MH chain reproduces the threshold prior x likelihood target (TV distance %.4f)", tv))

# --- threshold posterior: shared partition, all outcomes ------------------------------------------------------
k <- 2; N <- 12; T <- 6
z <- c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6)
D <- array(rnorm(N * (T + 1) * k), c(N, T + 1, k)); D[z > 3, , 1] <- D[z > 3, , 1] + 2
us <- UnitSufficientStats(D, "subject", match(z, sort(unique(z))))
ctx <- list(a_sigma = 0.01, b_sigma = 0.01)
states <- list(list(parents = 2L, mu = c(0, 0.3, 0), delta2 = 0.7), list(parents = integer(0), mu = c(0, 0, 0), delta2 = 1.2))
sgc <- list(n_units = 6L, positions = 2:6, log_odds = c(NA, rep(-1, 5)), max_thresholds = 3, unit_n = rep(2L, 6), min_group_size = 4)
cpx <- c(3L, 5L)
val <- ThresholdLogPosterior(cpx, us, states, sgc, ctx)
v_s <- SegmentIndexFromChangepoints(cpx, 6)[match(z, 1:6)]
agg_s <- AggregateStats(UnitSufficientStats(D, "subject"), v_s)
cpx <- c(3L, 5L)
ref <- sum(sapply(1:2, function(i) { idx <- c(1L, states[[i]]$parents + 1L)
  LogMarginalLikelihood(agg_s, i, idx, states[[i]]$mu[idx], states[[i]]$delta2, 0.01, 0.01) })) + 2 * (-1)
expect_close(val, ref, 1e-9, "threshold log posterior = sum over outcomes of the marginal likelihoods + prior")
sets6 <- unlist(lapply(0:3, function(m) if (m == 0) list(integer(0)) else combn(2:6, m, simplify = FALSE)), recursive = FALSE)
ex6 <- exp(sapply(sets6, ThresholdLogPosterior, unit_stats = us, states = states, sg = sgc, ctx = ctx) - max(sapply(sets6, ThresholdLogPosterior, unit_stats = us, states = states, sg = sgc, ctx = ctx)))
ex6 <- ex6 / sum(ex6)
cnt <- setNames(numeric(length(sets6)), sapply(sets6, key)); th <- integer(0)
for (it in 1:30000) { th <- UpdateThresholds(th, us, states, sgc, ctx)$thresholds; cnt[key(th)] <- cnt[key(th)] + 1 }
tv <- 0.5 * sum(abs(cnt / sum(cnt) - ex6))
expect_true(tv < 0.03, sprintf("UpdateThresholds targets the posterior over all threshold sets (TV distance %.4f)", tv))

# --- end-to-end: continuous static variable --------------------------------------------------------------------
set.seed(3)
grp <- SimulateStaticGrouping(60, "continuous", n_groups = 3, range = c(24, 32))
sim <- SimulateData(GroupHeterogeneousDBN(k = 4, n_groups = 3, epsilon = 1, max_parents = 2), N = 60, T = 8, allocation = grp$allocation)
dat <- ApplyMCARMissingness(sim$data, 0.1)
for (pr in c("exponential", "geometric")) {
  fit <- LUME_GH_static(dat, grp$static, "static", "continuous", threshold_prior = pr, epochs = 3000, standardize = TRUE, verbose_every = 0)
  tp <- ThresholdProbabilities(fit)
  top <- sort(tp$value[order(-tp$probability)][1:2])
  true_gap <- sapply(grp$thresholds, function(t) max(fit$static$values[fit$static$values <= t]))
  expect_close(top, sort(true_gap), 1e-9, sprintf("%s prior: the two most probable thresholds are those next to the true ones", pr))
  ari <- AdjustedRandIndex(fit$allocation[fit$epochs, ], sim$truth$allocation)
  expect_true(ari > 0.95, sprintf("%s prior: final grouping recovers the true groups (ARI %.2f)", pr, ari))
  expect_true(all(fit$allocation[fit$epochs, ][order(grp$static$static)] == cummax(fit$allocation[fit$epochs, ][order(grp$static$static)])),
              paste(pr, "prior: groups are intervals of the static variable"))
}
newz <- c(24.2, 27.5, 31.5)
asg <- AssignStaticGroups(fit, newz, iterations = fit$epochs)
expect_true(identical(as.integer(asg), 1L + findInterval(newz, fit$static$thresholds[[fit$epochs]], left.open = TRUE)), "new samples are assigned by the sampled thresholds")

# --- end-to-end: discrete static variable ----------------------------------------------------------------------
set.seed(5)
grp <- SimulateStaticGrouping(60, "discrete", n_groups = 3, n_levels = 6)
sim <- SimulateData(GroupHeterogeneousDBN(k = 4, n_groups = 3, epsilon = 1, max_parents = 2), N = 60, T = 8, allocation = grp$allocation)
dat <- ApplyMCARMissingness(sim$data, 0.1)
fit <- LUME_GH_static(dat, grp$static, "static", "discrete", epochs = 1500, standardize = TRUE, verbose_every = 0)
last <- fit$allocation[fit$epochs, ]
same_profile <- all(tapply(last, grp$static$static, function(x) length(unique(x))) == 1)
expect_true(same_profile, "samples with the same profile are always in the same group")
ari <- AdjustedRandIndex(last, sim$truth$allocation)
expect_true(ari > 0.9, sprintf("discrete grouping recovers the true groups (ARI %.2f, G = %d)", ari, max(last)))
asg <- AssignStaticGroups(fit, data.frame(static = factor(c("L1", "L2"), levels = levels(grp$static$static))), fit$epochs)
expect_true(all(asg == last[match(c("L1", "L2"), as.character(grp$static$static))]), "new samples are assigned through their profile")

# discrete case: prior_replicate tempers the SAME group allocation prior as LUME_GH (LogGroupAllocationPrior via
# ctx$prior_replicate, see tests/test_group_allocation.R for the exact-math verification), not the threshold
# prior - so an explicit prior_replicate must NOT trigger the "no effect under exponential" warning that applies
# only to the continuous case (threshold_prior still defaults positionally to "exponential" even though it is
# unused here, which is exactly the condition that warning must not fire on).
not_warned <- tryCatch({ LUME_GH_static(dat, grp$static, "static", "discrete", prior_replicate = 3L,
                                        epochs = 10, verbose_every = 0); FALSE },
                       warning = function(w) TRUE)
expect_true(!not_warned, "discrete static grouping: an explicit prior_replicate does not trigger the continuous-only \"no effect\" warning")

# --- ProfileGroupSummary / PlotProfileGroupSummary: profile-level co-allocation, robust to label switching ------
ps <- ProfileGroupSummary(fit, burn_in = 0.5, thin = 5)
expect_true(setequal(ps$profile_labels, levels(grp$static$static)), "one row per distinct profile, correctly labelled")
expect_close(unname(ps$profile_sizes[levels(grp$static$static)]), unname(table(grp$static$static)), 0, "profile sizes match the data")
expect_true(all(diag(ps$co_allocation) == 1), "a profile is always in the same group as itself")
expect_true(isTRUE(all.equal(ps$co_allocation, t(ps$co_allocation))), "co-allocation is symmetric")
expect_true(all(ps$co_allocation >= 0 & ps$co_allocation <= 1), "co-allocation values are probabilities")
# two profiles that truly belong to the same simulated group should co-occur with high posterior probability,
# two profiles from different simulated groups with low probability
truth_group_of_profile <- tapply(sim$truth$allocation, grp$static$static, unique)[ps$profile_labels]
same_truth <- outer(truth_group_of_profile, truth_group_of_profile, `==`)
expect_true(mean(ps$co_allocation[same_truth & row(same_truth) != col(same_truth)]) > 0.8,
            "profiles from the same true group are co-allocated with high posterior probability")
expect_true(mean(ps$co_allocation[!same_truth]) < 0.2,
            "profiles from different true groups are co-allocated with low posterior probability")
cont_fit <- LUME_GH_static(dat, grp$static, "static", "discrete", epochs = 10, verbose_every = 0)
cont_fit$static$kind <- "continuous"  # force the type check without paying for a real continuous fit
expect_true(err(ProfileGroupSummary(cont_fit)), "ProfileGroupSummary on a non-discrete static grouping fit is an error")
pdf(NULL)
expect_true(!inherits(try(PlotProfileGroupSummary(fit), silent = TRUE), "try-error"), "PlotProfileGroupSummary runs without error")
dev.off()

# --- minimum group size protects samples with extreme static values -------------------------------------------------
set.seed(8)
grp <- SimulateStaticGrouping(60, "continuous", n_groups = 3, range = c(24, 32))
grp$static$static[which.max(grp$static$static)] <- 60               # an outlier far away from all other values
sim <- SimulateData(GroupHeterogeneousDBN(k = 4, n_groups = 3, epsilon = 1, max_parents = 2), N = 60, T = 8, allocation = grp$allocation)
fit <- LUME_GH_static(sim$data, grp$static, "static", "continuous", min_group_size = 5, epochs = 1500, standardize = TRUE, verbose_every = 0)
smallest <- min(apply(fit$allocation, 1, function(a) min(table(a))))
expect_true(smallest >= 5, sprintf("no group with fewer than min_group_size samples in any iteration (smallest %d)", smallest))

# --- "exponential+poisson": additional Poisson(lambda_count) penalty on the number of thresholds ---------------
section("exponential+poisson threshold prior: additional, steepening penalty on the number of thresholds")
samples <- 1:8
static8 <- data.frame(Sample_Id = 8:1, z = c(20, 21, 23, 24, 30, 31, 40, 41))
base_spec <- list(static = static8, variables = "z", type = "continuous", sample_id = "Sample_Id", bounds = NULL,
                  lambda_threshold = 0.3, rho_threshold = NULL, max_thresholds = 7, min_group_size = 1)
sg_exp <- PrepareStaticGrouping(c(base_spec, list(threshold_prior = "exponential")), samples)
sg_epo <- PrepareStaticGrouping(c(base_spec, list(threshold_prior = "exponential+poisson", lambda_count = 2)), samples)
expect_true(identical(sg_exp$log_odds, sg_epo$log_odds), "the gap-based log-odds are identical between exponential and exponential+poisson (same lambda_threshold)")
expect_true(sg_epo$lambda_count == 2, "lambda_count is stored on the prepared grouping")

candidates <- sg_exp$positions
sets <- unlist(lapply(0:length(candidates), function(m) if (m == 0) list(integer(0)) else combn(candidates, m, simplify = FALSE)), recursive = FALSE)
for (s in sets) {
  expect_close(LogThresholdPrior(s, sg_epo), LogThresholdPrior(s, sg_exp) + LogPoissonMass(length(s), 2), 1e-12,
               sprintf("exponential+poisson log-prior = exponential log-prior + LogPoissonMass(|S|=%d, lambda_count)", length(s)))
}
sg_default <- PrepareStaticGrouping(c(base_spec, list(threshold_prior = "exponential+poisson")), samples)
expect_true(sg_default$lambda_count == 1, "lambda_count defaults to 1 when not supplied, even calling PrepareStaticGrouping directly")

# the marginal (log-odds) cost of adding one more threshold gets STEEPER as more are already present, unlike the
# plain exponential/geometric priors whose per-candidate cost does not depend on how many are already included.
# Isolate this from "different candidates sit behind different gaps" (already covered above) by using EQUALLY
# spaced values, so every candidate's own gap-based log-odds is identical under plain exponential.
static_even <- data.frame(Sample_Id = 6:1, z = seq(20, 25, by = 1))
even_spec <- list(static = static_even, variables = "z", type = "continuous", sample_id = "Sample_Id", bounds = NULL,
                  lambda_threshold = 0.5, rho_threshold = NULL, max_thresholds = 5, min_group_size = 1)
sg_exp_e <- PrepareStaticGrouping(c(even_spec, list(threshold_prior = "exponential")), 1:6)
sg_epo_e <- PrepareStaticGrouping(c(even_spec, list(threshold_prior = "exponential+poisson", lambda_count = 2)), 1:6)
one <- sg_exp_e$positions[1]; two <- sg_exp_e$positions[1:2]; three <- sg_exp_e$positions[1:3]
cost_exp_1 <- LogThresholdPrior(two, sg_exp_e) - LogThresholdPrior(one, sg_exp_e)
cost_exp_2 <- LogThresholdPrior(three, sg_exp_e) - LogThresholdPrior(two, sg_exp_e)
cost_epo_1 <- LogThresholdPrior(two, sg_epo_e) - LogThresholdPrior(one, sg_epo_e)
cost_epo_2 <- LogThresholdPrior(three, sg_epo_e) - LogThresholdPrior(two, sg_epo_e)
expect_close(cost_exp_2, cost_exp_1, 1e-9, "plain exponential: the (log-odds) cost of one more threshold does not depend on how many are already present")
expect_true(cost_epo_2 < cost_epo_1 - 0.05, sprintf("exponential+poisson: the cost of a 3rd threshold (%.2f) is steeper than the cost of the 2nd (%.2f)", cost_epo_2, cost_epo_1))

# --- end-to-end: WITHOUT any true grouping structure (a homogeneous DBN; grouping by the static variable is
# purely spurious), a permissive lambda_threshold makes plain "exponential" substantially over-fragment the
# sample into many groups on noise alone; the additional count penalty reins this back towards the true "1
# group" answer on the SAME data. This is exactly the failure mode reported in practice: the prior alone does
# not discourage extra groups strongly enough once the gap-based rate is not very conservative.
set.seed(21)
sim <- SimulateData(HomogeneousDBN(k = 5, max_parents = 3, coef_range = c(0.3, 1)), N = 60, T = 8)
static_noise <- data.frame(Sample_Id = 1:60, z = round(runif(60, 24, 32), 2))
dat <- ApplyMCARMissingness(sim$data, 0.1)
n_groups_by_prior <- sapply(c("exponential", "exponential+poisson"), function(pr) {
  fit <- LUME_GH_static(dat, static_noise, "z", "continuous", threshold_prior = pr,
                        lambda_threshold = 5, lambda_count = 0.3,
                        epochs = 3000, standardize = TRUE, verbose_every = 0)
  mean(GroupSummary(fit)$n_groups)
})
expect_true(n_groups_by_prior[["exponential+poisson"]] < n_groups_by_prior[["exponential"]] - 1,
            sprintf("with no true grouping structure and a permissive lambda_threshold, plain exponential over-fragments (%.2f groups); adding the count penalty pulls this back towards the true single group (%.2f)",
                    n_groups_by_prior[["exponential"]], n_groups_by_prior[["exponential+poisson"]]))

# --- prior_replicate: tempers the COUNT-based part of the threshold prior, not the gap-based exponential
# log-odds. A candidate's exponential log-odds is data-derived and can be positive (a threshold right before an
# unusually large gap is genuinely likely under the Poisson-process story), so replicating the WHOLE prior would
# sharpen whichever placement the data already favours instead of penalising the count - only "geometric"'s flat
# per-candidate cost and "exponential+poisson"'s Poisson(lambda_count) term are pure, sign-stable count penalties.
section("prior_replicate: tempers the count-based part of the threshold prior, not the gap-based exponential log-odds")
sg_rep1_default <- PrepareStaticGrouping(c(base_spec, list(threshold_prior = "exponential")), samples)
expect_true(identical(sg_rep1_default$prior_replicate, 1L), "prior_replicate defaults to 1 when calling PrepareStaticGrouping directly (no notion of 'number of regressions' at this level)")

# plain "exponential": prior_replicate is a documented no-op.
sg_exp_rep1 <- PrepareStaticGrouping(c(base_spec, list(threshold_prior = "exponential", prior_replicate = 1L)), samples)
sg_exp_rep3 <- PrepareStaticGrouping(c(base_spec, list(threshold_prior = "exponential", prior_replicate = 3L)), samples)
for (s in sets) {
  expect_close(LogThresholdPrior(s, sg_exp_rep3), LogThresholdPrior(s, sg_exp_rep1), 1e-12,
               sprintf("plain exponential: prior_replicate has no effect (|S|=%d)", length(s)))
}

# "geometric": the per-candidate cost is a flat constant (log(rho / (1 - rho))), already a pure count penalty,
# so prior_replicate safely scales the whole thing.
geo_spec <- c(base_spec, list(threshold_prior = "geometric", rho_threshold = 0.3))
sg_geo_rep1 <- PrepareStaticGrouping(c(geo_spec, list(prior_replicate = 1L)), samples)
sg_geo_rep3 <- PrepareStaticGrouping(c(geo_spec, list(prior_replicate = 3L)), samples)
for (s in sets) {
  expect_close(LogThresholdPrior(s, sg_geo_rep3), 3 * LogThresholdPrior(s, sg_geo_rep1), 1e-12,
               sprintf("geometric: prior_replicate=3 gives 3x the log-prior of prior_replicate=1 (|S|=%d)", length(s)))
}

# "exponential+poisson": only the Poisson(lambda_count) term is replicated, the gap-based log-odds are not.
sg_epo_rep1 <- PrepareStaticGrouping(c(base_spec, list(threshold_prior = "exponential+poisson", lambda_count = 2, prior_replicate = 1L)), samples)
sg_epo_rep3 <- PrepareStaticGrouping(c(base_spec, list(threshold_prior = "exponential+poisson", lambda_count = 2, prior_replicate = 3L)), samples)
for (s in sets) {
  expect_close(LogThresholdPrior(s, sg_epo_rep3) - LogThresholdPrior(s, sg_epo_rep1), 2 * LogPoissonMass(length(s), 2), 1e-12,
               sprintf("exponential+poisson: prior_replicate scales only the Poisson term, not the gap-based log-odds (|S|=%d)", length(s)))
}

# LUME_GH_static: prior_replicate must be a single positive integer when supplied.
bad_replicate <- function(val) tryCatch({ LUME_GH_static(dat, static_noise, "z", "continuous", prior_replicate = val, epochs = 1, verbose_every = 0); FALSE },
                                        error = function(e) TRUE)
expect_true(bad_replicate(2.5), "a non-integer prior_replicate is rejected")
expect_true(bad_replicate(0), "a non-positive prior_replicate is rejected")
expect_true(bad_replicate(c(1L, 2L)), "a non-scalar prior_replicate is rejected")

# an explicit prior_replicate under plain "exponential" is reported as having no effect.
warned <- tryCatch({ LUME_GH_static(dat, static_noise, "z", "continuous", threshold_prior = "exponential",
                                    prior_replicate = 3L, epochs = 10, verbose_every = 0); FALSE },
                   warning = function(w) TRUE)
expect_true(warned, "an explicit prior_replicate under plain \"exponential\" warns that it has no effect")

# end-to-end: on the SAME spurious-grouping scenario as the exponential+poisson demo above (no true grouping
# structure, permissive lambda_threshold), the DEFAULT prior_replicate (= number of fitted variables, 5 for
# HomogeneousDBN(k = 5)) tempers the Poisson count penalty more strongly than prior_replicate = 1, curbing
# over-fragmentation further.
n_groups_by_replicate <- sapply(list(`1` = 1L, default = NULL), function(pr) {
  args <- list(dat, static_noise, "z", "continuous", threshold_prior = "exponential+poisson",
              lambda_threshold = 5, lambda_count = 0.3, epochs = 3000, standardize = TRUE, verbose_every = 0)
  if (!is.null(pr)) args$prior_replicate <- pr
  fit <- do.call(LUME_GH_static, args)
  mean(GroupSummary(fit)$n_groups)
})
expect_true(n_groups_by_replicate[["default"]] < n_groups_by_replicate[["1"]],
            sprintf("default prior_replicate (= number of fitted variables) curbs over-fragmentation further (%.2f groups) relative to prior_replicate = 1 (%.2f groups)",
                    n_groups_by_replicate[["default"]], n_groups_by_replicate[["1"]]))
