section("UnitSufficientStatsRestricted: exact match against manual computation from the selected positions")
set.seed(61)
N <- 5; Ttot <- 6; k <- 2; p <- k + 1
D <- array(rnorm(N * (Ttot + 1) * k), c(N, Ttot + 1, k))
sel <- c(2L, 5L)   # predictor positions 2 and 5 -> transitions (2->3) and (5->6) only

usr_t <- UnitSufficientStatsRestricted(D, "time", NULL, sel)
Z <- cbind(1, matrix(D[, sel, , drop = FALSE], nrow = N * length(sel), ncol = k))
Y <- matrix(D[, sel + 1L, , drop = FALSE], nrow = N * length(sel), ncol = k)
agg_t <- AggregateStats(usr_t, rep(1L, usr_t$n_units))
expect_true(usr_t$n_units == length(sel), "unit = \"time\": one unit per selected position")
expect_close(sum(agg_t$n), N * length(sel), 0, "restricted stats use only the N x |sel_pos| selected transitions")
expect_close(agg_t$ZZ[, , 1], crossprod(Z), 1e-9, "restricted ZZ matches manual crossprod over the selected transitions only")
expect_close(agg_t$ZY[, , 1], crossprod(Z, Y), 1e-9, "restricted ZY matches manual crossprod over the selected transitions only")
expect_close(agg_t$YY[, 1], colSums(Y^2), 1e-9, "restricted YY matches manual colSums over the selected transitions only")

uos <- c(1, 2, 2, 1, 3)
usr_s <- UnitSufficientStatsRestricted(D, "subject", uos, sel)
agg_s <- AggregateStats(usr_s, seq_len(3))
for (u in 1:3) {
  rows <- which(uos == u)
  Zu <- cbind(1, matrix(D[rows, sel, , drop = FALSE], nrow = length(rows) * length(sel), ncol = k))
  Yu <- matrix(D[rows, sel + 1L, , drop = FALSE], nrow = length(rows) * length(sel), ncol = k)
  expect_close(agg_s$ZZ[, , u], crossprod(Zu), 1e-9, sprintf("unit = \"subject\": unit %d ZZ matches its mapped samples' selected transitions", u))
}

section("GroupCandidateScores: restricted_us sources one outcome's own term from its own (smaller) restricted stats")
set.seed(63)
N2 <- 6; k2 <- 2; n_time2 <- 5
D2 <- array(rnorm(N2 * (n_time2 + 1) * k2), c(N2, n_time2 + 1, k2))
us2 <- UnitSufficientStats(D2, "subject")
sel2 <- 4L   # only the transition (4 -> 5) is "real" for outcome 2
usr2 <- UnitSufficientStatsRestricted(D2, "subject", NULL, sel2)
restricted_us2 <- list(NULL, usr2)   # outcome 1 unrestricted, outcome 2 restricted
ctx2 <- list(a_sigma = 0.01, b_sigma = 0.01, lambda_groups = 0.5, p = k2 + 1, k = k2)
states2 <- list(list(parents = 1L, mu = c(0, 0.2, 0), delta2 = 0.9),
                list(parents = integer(0), mu = numeric(3), delta2 = 1.1))
v2 <- c(1, 1, 2, 2, 3, 3); s2 <- 2
res2 <- GroupCandidateScores(v2, s2, us2, states2, ctx2, restricted_us2)
brute2 <- sapply(seq_along(res2$score), function(cand) {
  vv <- v2; others <- setdiff(seq_len(N2), s2)
  labels <- sort(unique(v2[others])); vv <- match(v2, labels); vv[s2] <- cand
  idx1 <- c(1L, states2[[1]]$parents + 1L)
  ll1 <- LogMarginalLikelihood(AggregateStats(us2, vv), 1, idx1, states2[[1]]$mu[idx1], states2[[1]]$delta2, ctx2$a_sigma, ctx2$b_sigma)
  idx2 <- c(1L, states2[[2]]$parents + 1L)
  ll2 <- LogMarginalLikelihood(AggregateStats(usr2, vv), 2, idx2, states2[[2]]$mu[idx2], states2[[2]]$delta2, ctx2$a_sigma, ctx2$b_sigma)
  # labelled prior (G! labellings) and probability of picking s2 from the candidate, 1 / (groups x size of its group)
  ll1 + ll2 + LogGroupAllocationPrior(tabulate(vv, max(vv)), ctx2$lambda_groups) + lgamma(max(vv) + 1) -
    log(max(vv)) - log(sum(vv == vv[s2]))
})
expect_close(res2$score, brute2, 1e-8,
            "restricted outcome's own term = AggregateStats(restricted_us, v); the unrestricted outcome's term is unaffected")

section("ThresholdLogPosterior: restricted_us sources one outcome's own term from its own restricted stats")
set.seed(65)
N3 <- 12; T3 <- 6
z3 <- c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6)
D3 <- array(rnorm(N3 * (T3 + 1) * 2), c(N3, T3 + 1, 2))
us3 <- UnitSufficientStats(D3, "subject", match(z3, sort(unique(z3))))
usr3 <- UnitSufficientStatsRestricted(D3, "subject", match(z3, sort(unique(z3))), T3)   # only the last transition is "real" for outcome 2
restricted_us3 <- list(NULL, usr3)
ctx3 <- list(a_sigma = 0.01, b_sigma = 0.01)
states3 <- list(list(parents = 2L, mu = c(0, 0.3, 0), delta2 = 0.7), list(parents = integer(0), mu = c(0, 0, 0), delta2 = 1.2))
sg3 <- list(n_units = 6L, positions = 2:6, log_odds = c(NA, rep(-1, 5)), max_thresholds = 3, unit_n = rep(2L, 6), min_group_size = 1)
cp3 <- c(3L, 5L)
val3 <- ThresholdLogPosterior(cp3, us3, states3, sg3, ctx3, restricted_us3)
v_s3 <- SegmentIndexFromChangepoints(cp3, 6)
idx31 <- c(1L, states3[[1]]$parents + 1L); idx32 <- c(1L, states3[[2]]$parents + 1L)
ref3 <- LogMarginalLikelihood(AggregateStats(us3, v_s3), 1, idx31, states3[[1]]$mu[idx31], states3[[1]]$delta2, 0.01, 0.01) +
        LogMarginalLikelihood(AggregateStats(usr3, v_s3), 2, idx32, states3[[2]]$mu[idx32], states3[[2]]$delta2, 0.01, 0.01) +
        LogThresholdPrior(cp3, sg3)
expect_close(val3, ref3, 1e-9,
            "restricted outcome's own term = AggregateStats(restricted_us, thresholds); the unrestricted outcome's term is unaffected")

section("ResolveDeltaPrior / ValidateDeltaPrior: per-outcome alpha_delta/beta_delta, auto-scaled by 1/frac for a restricted outcome")
k5 <- 4; n_time5 <- 20
restricted_idx5 <- 3L
restricted_predictor_pos5 <- list(c(5L, 12L))          # 2 of the 20 transitions are "real" for outcome 3: frac = 2/20 = 0.1

# scalar alpha_delta/beta_delta: broadcast to every outcome, then beta_delta (only) scaled by 1/frac for the
# restricted outcome; alpha_delta is left untouched (same prior confidence, only its target scale changes via beta).
dp_scalar <- ResolveDeltaPrior(2, 0.2, k5, restricted_idx5, restricted_predictor_pos5, n_time5)
expect_close(dp_scalar$alpha_delta, rep(2, k5), 0, "scalar alpha_delta: broadcast unchanged to every outcome, including the restricted one")
expect_close(dp_scalar$beta_delta, c(0.2, 0.2, 0.2 / 0.1, 0.2), 1e-12,
            "scalar beta_delta: broadcast to every outcome, then divided by frac=0.1 for the restricted outcome only (0.2 -> 2)")

# an explicit length-k vector is used exactly as given for EVERY outcome, including the restricted one - no
# auto-scaling, since the caller has already taken explicit control.
alpha_vec <- c(3, 1.5, 7, 2); beta_vec <- c(0.1, 0.3, 0.05, 0.2)
dp_vec <- ResolveDeltaPrior(alpha_vec, beta_vec, k5, restricted_idx5, restricted_predictor_pos5, n_time5)
expect_close(dp_vec$alpha_delta, alpha_vec, 0, "length-k alpha_delta vector: used as given, no auto-scaling even for the restricted outcome")
expect_close(dp_vec$beta_delta, beta_vec, 0, "length-k beta_delta vector: used as given, no auto-scaling even for the restricted outcome")

# mixed: alpha_delta given as a vector (used as-is), beta_delta left scalar (broadcast + auto-scaled).
dp_mixed <- ResolveDeltaPrior(alpha_vec, 0.2, k5, restricted_idx5, restricted_predictor_pos5, n_time5)
expect_close(dp_mixed$alpha_delta, alpha_vec, 0, "vector alpha_delta and scalar beta_delta can be mixed: alpha_delta used as given")
expect_close(dp_mixed$beta_delta, c(0.2, 0.2, 2, 0.2), 1e-12, "...while beta_delta is still broadcast + auto-scaled for the restricted outcome")

# no restricted variables at all: scalar behaves exactly as a plain broadcast, no scaling anywhere.
dp_none <- ResolveDeltaPrior(2, 0.2, k5, integer(0), list(), n_time5)
expect_close(dp_none$alpha_delta, rep(2, k5), 0, "no restricted_times: alpha_delta is a plain broadcast")
expect_close(dp_none$beta_delta, rep(0.2, k5), 0, "no restricted_times: beta_delta is a plain broadcast, no scaling")

err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
set.seed(73)
sim_dp <- SimulateData(HomogeneousDBN(k = 3, max_parents = 1, coef_range = c(0.3, 1)), N = 10, T = 4)
expect_true(err(LUME_DBN(sim_dp$data, alpha_delta = c(1, 2), epochs = 1, verbose_every = 0)),
           "alpha_delta of the wrong length (neither 1 nor k) is rejected")
expect_true(err(LUME_DBN(sim_dp$data, beta_delta = -1, epochs = 1, verbose_every = 0)),
           "a non-positive beta_delta is rejected")
expect_true(err(LUME_DBN(sim_dp$data, alpha_delta = c(1, 2, Inf), epochs = 1, verbose_every = 0)),
           "a non-finite alpha_delta entry is rejected")
expect_true(!err(LUME_DBN(sim_dp$data, alpha_delta = c(1, 2, 3), beta_delta = 0.5, epochs = 2, imputation_period = 2, verbose_every = 0)),
           "a length-k alpha_delta vector together with a scalar beta_delta is accepted")

# end-to-end: fit$settings$alpha_delta/beta_delta (== the resolved ctx) reflect the expected per-outcome values.
sim_dp2 <- SimulateData(HomogeneousDBN(k = 3, max_parents = 1, coef_range = c(0.3, 1)), N = 10, T = 8)
dat_dp2 <- sim_dp2$data; dat_dp2$X_1[dat_dp2$Time != 8] <- NA
fit_dp2 <- LUME_DBN(dat_dp2, restricted_times = list(X_1 = 8), epochs = 2, imputation_period = 2, verbose_every = 0)
expect_close(fit_dp2$settings$alpha_delta, rep(2, 3), 0, "fit$settings$alpha_delta: default alpha_delta broadcast to every outcome, unscaled")
expect_close(fit_dp2$settings$beta_delta, c(0.2 / (1 / 8), 0.2, 0.2), 1e-9,
            "fit$settings$beta_delta: default beta_delta broadcast and auto-scaled by 1/frac (frac = 1/8) for the restricted outcome X_1 only")
fit_dp3 <- LUME_DBN(dat_dp2, restricted_times = list(X_1 = 8), beta_delta = c(9, 9, 9), epochs = 2, imputation_period = 2, verbose_every = 0)
expect_close(fit_dp3$settings$beta_delta, c(9, 9, 9), 0, "an explicit length-k beta_delta overrides the auto-scaling entirely, even for the restricted outcome")

section("UpdateParameters: draws delta2 from the OUTCOME-specific alpha_delta/beta_delta (ctx is a length-k vector)")
set.seed(75)
Dp <- array(rnorm(6 * 4 * 2), c(6, 4, 2))
usp <- UnitSufficientStats(Dp, "time")
aggp <- AggregateStats(usp, rep(1L, 3))
st1 <- list(parents = integer(0), mu = c(0), delta2 = 1)
ctxp <- list(a_sigma = 0.01, b_sigma = 0.01, p = 3L, alpha_delta = c(1000, 2), beta_delta = c(0.001, 0.2))
set.seed(1); out1 <- UpdateParameters(st1, 1, aggp, ctxp)$delta2   # outcome 1: IG(1000, 0.001) -> delta2 tightly near ~0.001/999
set.seed(1); out2 <- UpdateParameters(st1, 2, aggp, ctxp)$delta2   # outcome 2: IG(2, 0.2) -> ordinary default prior, much larger draws typically
expect_true(out1 < 0.01 && out2 > out1 * 5,
           sprintf("outcome 1 (tight IG(1000,0.001) prior) draws a much smaller delta2 (%.4f) than outcome 2 (default IG(2,0.2) prior, %.4f), confirming UpdateParameters indexes ctx$alpha_delta/beta_delta by `outcome`", out1, out2))

section("restricted_times validation: fails fast on bad names/times/missingness, accepts a valid spec")
set.seed(71)
sim_v <- SimulateData(HomogeneousDBN(k = 2, max_parents = 1, coef_range = c(0.3, 1)), N = 8, T = 5)
dat_v <- sim_v$data
err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
expect_true(err(LUME_DBN(dat_v, restricted_times = list(not_a_var = 5), epochs = 1, verbose_every = 0)),
           "restricted_times names a variable not in the data: error")
expect_true(err(LUME_DBN(dat_v, restricted_times = list(X_1 = 99), epochs = 1, verbose_every = 0)),
           "restricted_times gives a time value not present in the data: error")
expect_true(err(LUME_DBN(dat_v, restricted_times = list(X_1 = 0), epochs = 1, verbose_every = 0)),
           "restricted_times cannot include the first time point: error")
expect_true(err(LUME_DBN(dat_v, restricted_times = list(5), epochs = 1, verbose_every = 0)),
           "an unnamed restricted_times entry: error")
expect_true(err(LUME_DBN(dat_v, restricted_times = setNames(list(5, 5), c("X_1", "X_1")), epochs = 1, verbose_every = 0)),
           "a duplicated restricted_times name: error")
dat_miss <- dat_v
dat_miss$X_1[dat_miss$Time == 5][1] <- NA
expect_true(err(LUME_DBN(dat_miss, restricted_times = list(X_1 = 5), epochs = 1, verbose_every = 0)),
           "restricted_times names a variable with a missing value at that time point (for at least one sample): error")
expect_true(!err(LUME_DBN(dat_v, restricted_times = list(X_1 = 5), epochs = 2, imputation_period = 2, verbose_every = 0)),
           "restricted_times on a genuinely, fully observed time point: no error")

section("NH: a restricted variable's changepoints stay empty (a single segment) for the whole run")
set.seed(73)
sim_nh <- SimulateData(NonHomogeneousDBN(k = 3, changepoints = EquallySpacedChangepoints(30, 1), epsilon = 0.5,
                                        max_parents = 1, normalise = FALSE), N = 15, T = 30)
dat_nh <- sim_nh$data
dat_nh$X_1[dat_nh$Time != 30] <- NA
fit_nh <- LUME_NH(dat_nh, restricted_times = list(X_1 = 30), epochs = 200, imputation_period = 20,
                  standardize = TRUE, verbose_every = 0)
cps_x1 <- fit_nh$posterior$X_1$changepoints
expect_true(all(vapply(cps_x1, length, integer(1)) == 0L),
           "restricted variable X_1's changepoints are integer(0) (single segment) in every retained iteration")

section("prior_replicate default: 1 for the allocation vector; fitted minus restricted variables for thresholds")
set.seed(75)
sim_gh3 <- SimulateData(HomogeneousDBN(k = 4, max_parents = 2, coef_range = c(0.3, 1)), N = 10, T = 4)
dat_gh3 <- sim_gh3$data
dat_gh3$X_1[dat_gh3$Time != 4] <- NA
fit_default <- LUME_GH(dat_gh3, restricted_times = list(X_1 = 4), epochs = 2, imputation_period = 2, verbose_every = 0)
expect_true(identical(fit_default$settings$prior_replicate, 1L), "LUME_GH: default prior_replicate = 1")

grp3 <- SimulateStaticGrouping(10, "discrete", n_groups = 2, n_levels = 4)
fit_static_default <- LUME_GH_static(dat_gh3, grp3$static, "static", "discrete", restricted_times = list(X_1 = 4),
                                     epochs = 2, imputation_period = 2, verbose_every = 0)
expect_true(identical(fit_static_default$settings$prior_replicate, 1L), "LUME_GH_static, discrete: default prior_replicate = 1")

static_z <- data.frame(Sample_Id = unique(dat_gh3$Sample_Id)); static_z$z <- runif(nrow(static_z))
fit_cont_default <- LUME_GH_static(dat_gh3, static_z, "z", "continuous", restricted_times = list(X_1 = 4),
                                   threshold_prior = "geometric", min_group_size = 2,
                                   epochs = 2, imputation_period = 2, verbose_every = 0)
expect_true(identical(fit_cont_default$settings$prior_replicate, 3L), "LUME_GH_static, continuous: default prior_replicate = 4 - 1 = 3")

sim_gh4 <- SimulateData(HomogeneousDBN(k = 2, max_parents = 1, coef_range = c(0.3, 1)), N = 8, T = 4)
dat_gh4 <- sim_gh4$data
dat_gh4$X_1[dat_gh4$Time != 4] <- NA
dat_gh4$X_2[dat_gh4$Time != 4] <- NA
static_z4 <- data.frame(Sample_Id = unique(dat_gh4$Sample_Id)); static_z4$z <- runif(nrow(static_z4))
fit_floor <- LUME_GH_static(dat_gh4, static_z4, "z", "continuous", restricted_times = list(X_1 = 4, X_2 = 4),
                            threshold_prior = "geometric", min_group_size = 2,
                            epochs = 2, imputation_period = 2, verbose_every = 0)
expect_true(identical(fit_floor$settings$prior_replicate, 1L), "prior_replicate default is floored at 1 when every variable is restricted")

section("End-to-end recovery: an outcome latent except the final time point (self-loop + a real parent, 3 groups) is recovered by restricted_times, and collapses without it")
set.seed(81)
N4 <- 400; Tn4 <- 13
TRUE_ICPT <- c(A = -1.5, B = 0, C = 1.5)
TRUE_SELF <- 0.6; TRUE_W1 <- 0.7
group4 <- rep(names(TRUE_ICPT), length.out = N4)
static4 <- data.frame(Sample_Id = seq_len(N4), group = group4)
W1 <- matrix(NA_real_, N4, Tn4 + 1); W1[, 1] <- 0
for (t in 2:(Tn4 + 1)) W1[, t] <- 0.3 * W1[, t - 1] + rnorm(N4)
Y <- matrix(NA_real_, N4, Tn4 + 1); icptY <- TRUE_ICPT[group4]; Y[, 1] <- icptY
for (t in 2:(Tn4 + 1)) Y[, t] <- icptY + TRUE_SELF * Y[, t - 1] + TRUE_W1 * W1[, t - 1] + rnorm(N4)
long4 <- expand.grid(Sample_Id = seq_len(N4), Time = 0:Tn4); long4 <- long4[order(long4$Sample_Id, long4$Time), ]
long4$w1 <- as.vector(t(W1))
long4$y <- NA_real_; long4$y[long4$Time == Tn4] <- Y[cbind(long4$Sample_Id[long4$Time == Tn4], Tn4 + 1)]
edge_scores4 <- matrix(0L, 2, 2, dimnames = list(c("w1", "y"), c("w1", "y")))
diag(edge_scores4) <- 5L; edge_scores4["y", "w1"] <- 5L

# Each fit has its own seed, so that the outcome does not depend on how many random numbers earlier code used.
# The second assertion below is seed-sensitive: without restricted_times some runs still separate the groups.
set.seed(1)
fit_restricted <- LUME_GH_static(long4, static4, "group", "discrete", structure_prior = "expert", edge_scores = edge_scores4,
                                 self_loop = TRUE, restricted_times = list(y = Tn4),
                                 epochs = 3000, imputation_period = 10, standardize = FALSE, verbose_every = 0)
set.seed(1001)
fit_unrestricted <- LUME_GH_static(long4, static4, "group", "discrete", structure_prior = "expert", edge_scores = edge_scores4,
                                   self_loop = TRUE, epochs = 3000, imputation_period = 10, standardize = FALSE, verbose_every = 0)

# Canonicalize across MCMC iterations: group labels are not identified (the collapsed Gibbs sampler can permute
# which raw label a profile currently holds between iterations), so match each TRUE group's raw label per
# iteration (by majority vote of its members' current allocation) before averaging beta across iterations.
CanonicalMeanBeta <- function(fit, group_vec, true_groups, outcome_name, burn_frac = 0.5, thin = 5) {
  keep <- seq(floor(fit$epochs * burn_frac) + 1, fit$epochs, by = thin)
  betas <- fit$posterior[[outcome_name]]$beta[keep]
  raw_label_for_true <- lapply(keep, function(it) {
    alloc_it <- fit$allocation[it, ]
    vapply(true_groups, function(g) as.integer(names(which.max(table(alloc_it[group_vec == g])))), integer(1))
  })
  H <- sapply(betas, nrow); Hmode <- as.integer(names(which.max(table(H))))
  sel_idx <- which(H == Hmode)
  reordered <- lapply(sel_idx, function(ii) betas[[ii]][raw_label_for_true[[ii]], , drop = FALSE])
  Reduce(`+`, reordered) / length(reordered)
}

true_groups4 <- names(TRUE_ICPT)
mean_beta_restricted <- CanonicalMeanBeta(fit_restricted, group4, true_groups4, "y")
mean_beta_unrestricted <- CanonicalMeanBeta(fit_unrestricted, group4, true_groups4, "y")
self_col4 <- 1L + match("y", fit_restricted$variables)
w1_col4 <- 1L + match("w1", fit_restricted$variables)

icpt_restricted <- mean_beta_restricted[, 1]
icpt_unrestricted <- mean_beta_unrestricted[, 1]
names(icpt_restricted) <- true_groups4; names(icpt_unrestricted) <- true_groups4

expect_close(icpt_restricted, TRUE_ICPT[true_groups4], 0.6,
            "restricted_times: the group intercepts of a BPD-like outcome (latent except the last time point) are recovered close to the true values")
expect_true(diff(range(icpt_restricted)) > 2,
           sprintf("restricted_times: group intercepts are clearly differentiated (range %.2f)", diff(range(icpt_restricted))))
expect_true(diff(range(icpt_unrestricted)) < diff(range(icpt_restricted)) - 0.3,
           sprintf("without restricted_times, the same outcome's group intercepts are pulled measurably closer together (range %.2f vs %.2f with restricted_times)",
                   diff(range(icpt_unrestricted)), diff(range(icpt_restricted))))

self_restricted <- mean(mean_beta_restricted[, self_col4]); w1_restricted <- mean(mean_beta_restricted[, w1_col4])
expect_close(self_restricted, TRUE_SELF, 0.35, "restricted_times: the self-loop coefficient is recovered close to the true value")
expect_close(w1_restricted, TRUE_W1, 0.35, "restricted_times: the w1 coefficient is recovered close to the true value")
