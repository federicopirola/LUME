section("End-to-end recovery on simulated data (short runs)")
set.seed(21)
sim <- SimulateData(HomogeneousDBN(k = 6, max_parents = 3), N = 40, T = 10)
dat <- ApplyMCARMissingness(sim$data, 0.15)
fit <- LUME_DBN(dat, epochs = 3000, standardize = TRUE, verbose_every = 0)
auc <- EdgeAUCPR(sim$truth$adjacency, EdgeInclusionProbabilities(fit))
expect_true(auc > 0.9, sprintf("LUME_DBN: AUC-PR %.2f > 0.9 with 15%% missing values", auc))

set.seed(3)
sim <- SimulateData(NonHomogeneousDBN(k = 5, changepoints = EquallySpacedChangepoints(60, 1), epsilon = 0.8,
                                      max_parents = 2, normalise = FALSE), N = 10, T = 60)
dat <- ApplyMCARMissingness(sim$data, 0.1)
fit <- LUME_NH(dat, epochs = 3000, standardize = TRUE, verbose_every = 0)
auc <- EdgeAUCPR(sim$truth$adjacency, EdgeInclusionProbabilities(fit))
expect_true(auc > 0.85, sprintf("LUME_NH: AUC-PR %.2f > 0.85", auc))
with_parents <- which(rowSums(sim$truth$adjacency) > 0)
best <- sapply(with_parents, function(i) max(ChangepointProbabilities(fit, i)))
i <- with_parents[which.max(best)]
modal <- as.integer(names(which.max(ChangepointProbabilities(fit, i))))
expect_true(abs(modal - sim$truth$changepoints) <= 3,
            sprintf("LUME_NH: modal changepoint %d of outcome %d close to the true one (%d)", modal, i, sim$truth$changepoints))

set.seed(23)
sim <- SimulateData(GroupHeterogeneousDBN(k = 4, n_groups = 3, epsilon = 1, max_parents = 2), N = 45, T = 8)
dat <- ApplyMCARMissingness(sim$data, 0.1)
fit <- LUME_GH(dat, epochs = 1500, standardize = TRUE, verbose_every = 0)
auc <- EdgeAUCPR(sim$truth$adjacency, EdgeInclusionProbabilities(fit))
last <- fit$allocation[fit$epochs, ]
ari <- AdjustedRandIndex(last, sim$truth$allocation)
expect_true(auc > 0.85, sprintf("LUME_GH: AUC-PR %.2f > 0.85", auc))
expect_true(ari > 0.5, sprintf("LUME_GH: adjusted Rand index of the final allocation %.2f > 0.5 (G = %d)", ari, max(last)))
