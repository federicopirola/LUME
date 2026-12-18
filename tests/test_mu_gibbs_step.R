section("Extra mu Gibbs step (resample_mu_every_iteration): NH and GH")
# The basic schedule only updates mu jointly with an ACCEPTED parent-set / changepoint move (NH) - once structure has
# converged and proposals are mostly rejected, mu stops being resampled under that schedule. With
# resample_mu_every_iteration = TRUE (the default), mu is additionally redrawn from its ordinary Gibbs full
# conditional every iteration, given the current (possibly unchanged) structure. This is checked directly:
# whenever the parent set (and, for NH, the changepoint set) is IDENTICAL between two consecutive stored
# iterations, mu must be UNCHANGED under FALSE (nothing else could have touched it) and is expected to DIFFER
# under TRUE (a fresh continuous draw).
StableMuPairs <- function(fit, outcome, need_changepoints = FALSE) {
  post <- fit$posterior[[outcome]]
  edges <- post$edges
  same_parents <- rowSums(edges[-1, , drop = FALSE] != edges[-nrow(edges), , drop = FALSE]) == 0
  if (need_changepoints) {
    same_cp <- vapply(seq_len(nrow(edges) - 1), function(t) identical(post$changepoints[[t]], post$changepoints[[t + 1]]), logical(1))
    same_parents <- same_parents & same_cp
  }
  which(same_parents)
}

set.seed(31)
sim <- SimulateData(NonHomogeneousDBN(k = 4, changepoints = EquallySpacedChangepoints(20, 1), epsilon = 0.8, max_parents = 2, normalise = FALSE), N = 12, T = 20)
dat <- sim$data
fit_on <- LUME_NH(dat, epochs = 1500, resample_mu_every_iteration = TRUE, standardize = TRUE, verbose_every = 0)
fit_off <- LUME_NH(dat, epochs = 1500, resample_mu_every_iteration = FALSE, standardize = TRUE, verbose_every = 0)
i <- which.max(rowSums(sim$truth$adjacency))
pairs_on <- StableMuPairs(fit_on, i, need_changepoints = TRUE)
pairs_off <- StableMuPairs(fit_off, i, need_changepoints = TRUE)
expect_true(length(pairs_off) > 20 && length(pairs_on) > 20, "enough structure-stable consecutive iterations in both runs to compare")
unchanged_off <- mean(sapply(pairs_off, function(t) identical(fit_off$posterior[[i]]$mu[t, ], fit_off$posterior[[i]]$mu[t + 1, ])))
changed_on <- mean(sapply(pairs_on, function(t) !identical(fit_on$posterior[[i]]$mu[t, ], fit_on$posterior[[i]]$mu[t + 1, ])))
expect_true(unchanged_off > 0.95, sprintf("NH, resample_mu_every_iteration = FALSE: mu is unchanged across structure-stable iterations (%.0f%% of pairs, matching the basic schedule)", 100 * unchanged_off))
expect_true(changed_on > 0.95, sprintf("NH, resample_mu_every_iteration = TRUE (default): mu is freshly resampled even when structure is unchanged (%.0f%% of pairs)", 100 * changed_on))

set.seed(32)
sim <- SimulateData(GroupHeterogeneousDBN(k = 4, n_groups = 3, epsilon = 1, max_parents = 2), N = 30, T = 8)
dat <- sim$data
fit_on <- LUME_GH(dat, epochs = 1500, resample_mu_every_iteration = TRUE, standardize = TRUE, verbose_every = 0)
fit_off <- LUME_GH(dat, epochs = 1500, resample_mu_every_iteration = FALSE, standardize = TRUE, verbose_every = 0)
i <- which.max(rowSums(sim$truth$adjacency))
pairs_on <- StableMuPairs(fit_on, i)
pairs_off <- StableMuPairs(fit_off, i)
expect_true(length(pairs_off) > 20 && length(pairs_on) > 20, "enough parent-set-stable consecutive iterations in both GH runs to compare")
# GH's group-allocation step already resamples mu once per block regardless, so FALSE is not fully frozen here -
# only the WITHIN-block iterations (structure-stable pairs that are not the block boundary) stay unchanged.
block <- fit_off$imputation_period
within_block_off <- pairs_off[pairs_off %% block != 0]
unchanged_off <- mean(sapply(within_block_off, function(t) identical(fit_off$posterior[[i]]$mu[t, ], fit_off$posterior[[i]]$mu[t + 1, ])))
changed_on <- mean(sapply(pairs_on, function(t) !identical(fit_on$posterior[[i]]$mu[t, ], fit_on$posterior[[i]]$mu[t + 1, ])))
expect_true(length(within_block_off) > 10, "enough within-block parent-set-stable pairs to test GH's FALSE behaviour")
expect_true(unchanged_off > 0.95, sprintf("GH, resample_mu_every_iteration = FALSE: mu is unchanged WITHIN a block when the parent set is unchanged (%.0f%% of pairs)", 100 * unchanged_off))
expect_true(changed_on > 0.95, sprintf("GH, resample_mu_every_iteration = TRUE (default): mu is freshly resampled every iteration even when the parent set is unchanged (%.0f%% of pairs)", 100 * changed_on))

section("The extra mu step does not change what the chain targets, only how fast it mixes")
set.seed(33)
sim <- SimulateData(GroupHeterogeneousDBN(k = 4, n_groups = 2, epsilon = 1, max_parents = 2), N = 40, T = 8)
dat <- ApplyMCARMissingness(sim$data, 0.1)
fit_on <- LUME_GH(dat, epochs = 4000, resample_mu_every_iteration = TRUE, standardize = TRUE, verbose_every = 0)
fit_off <- LUME_GH(dat, epochs = 4000, resample_mu_every_iteration = FALSE, standardize = TRUE, verbose_every = 0)
auc_on <- EdgeAUCPR(sim$truth$adjacency, EdgeInclusionProbabilities(fit_on))
auc_off <- EdgeAUCPR(sim$truth$adjacency, EdgeInclusionProbabilities(fit_off))
expect_true(auc_on > 0.85 && auc_off > 0.85, sprintf("structure recovery is good with either setting (TRUE %.2f, FALSE %.2f) - this is a mixing aid, not a model change", auc_on, auc_off))
