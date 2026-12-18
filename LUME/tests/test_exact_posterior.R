section("LUME_DBN posterior vs exact enumeration (complete data)")
set.seed(5)
k <- 4; F <- 3
sim <- SimulateData(HomogeneousDBN(k = k, max_parents = 2, coef_range = c(0.1, 0.5)), N = 20, T = 8)
D <- LongToDataArray(sim$data)$D
agg <- AggregateStats(UnitSufficientStats(D, "time"), rep(1L, dim(D)[2] - 1L))
grid <- seq(log(1e-5), log(1e4), length.out = 600)
exact <- matrix(0, k, k)
for (i in 1:k) {
  cand <- setdiff(1:k, i)
  subs <- unlist(lapply(0:F, function(m) if (m == 0) list(integer(0)) else combn(cand, m, simplify = FALSE)), recursive = FALSE)
  lw <- sapply(subs, function(pa) {
    idx <- c(1L, pa + 1L)
    l <- sapply(grid, function(g) LogMarginalLikelihood(agg, i, idx, numeric(length(idx)), exp(g), 0.01, 0.01) +
                  LogInverseGammaDensity(exp(g), 2, 0.2) + g)
    m <- max(l); m + log(sum(exp(l - m)) * (grid[2] - grid[1])) + LogParentSetPrior(length(pa), 1, F)
  })
  w <- exp(lw - max(lw)); w <- w / sum(w)
  for (r in seq_along(subs)) exact[i, subs[[r]]] <- exact[i, subs[[r]]] + w[r]
}
fit <- LUME_DBN(sim$data, epochs = 30000, max_parents = F, verbose_every = 0)
est <- unname(EdgeInclusionProbabilities(fit, burn_in = 0.2, thin = 5))
expect_close(est, exact, 0.03, "posterior edge inclusion probabilities match the exact posterior")
