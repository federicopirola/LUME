section("RandomChangepoints: minimum distance, uniform over the valid configurations")
Lengths <- function(cp, T) diff(c(1L, cp, T + 1L))        # transitions in every segment
set.seed(601)
draws <- replicate(2000, RandomChangepoints(100, 4, 10), simplify = FALSE)
expect_true(all(vapply(draws, function(cp) length(cp) == 4 && !is.unsorted(cp, strictly = TRUE) && all(Lengths(cp, 100) >= 10) &&
                         min(cp) >= 2 && max(cp) <= 100, logical(1))), "4 changepoints in 2..T, every segment (first and last included) at least 10 transitions")
expect_true(any(vapply(draws, function(cp) min(Lengths(cp, 100)) == 10, logical(1))), "the minimum distance is attained")
one <- replicate(11000, RandomChangepoints(30, 1, 10))
expect_true(setequal(unique(one), 11:21), "T = 30, one changepoint: all valid positions 11..21 and no others")
expect_close(as.numeric(table(one)) / length(one), rep(1 / 11, 11), 0.015, "uniform over the valid positions")
sets <- RandomChangepoints(100, 1, 10, n_sets = 10)
expect_true(is.list(sets) && length(sets) == 10 && length(unique(unlist(sets))) > 1, "n_sets returns independent draws")
expect_true(length(RandomChangepoints(100, 0)) == 0, "no changepoints")
expect_true(inherits(try(RandomChangepoints(30, 3, 10), silent = TRUE), "try-error"), "an impossible configuration is rejected")

section("NonHomogeneousDBN / SimulateData: changepoints that differ across regressions")
cp_vec <- c(20L, 60L)
set.seed(603); m_shared <- NonHomogeneousDBN(k = 5, changepoints = cp_vec, epsilon = 0.3)
set.seed(603); m_list <- NonHomogeneousDBN(k = 5, changepoints = rep(list(cp_vec), 5), epsilon = 0.3)
expect_true(identical(m_shared$coefficients, m_list$coefficients) && identical(m_shared$adjacency, m_list$adjacency), "the same changepoints given as a list give the same model")
set.seed(605); d1 <- SimulateData(m_shared, 3, 100)$data
set.seed(605); d2 <- SimulateData(m_list, 3, 100)$data
expect_true(identical(d1, d2), "and the same data")
set.seed(608); cp_random <- RandomChangepoints(100, 2, 10, n_sets = 5)     # own random stream, drawn before the model
set.seed(607); m_eq <- NonHomogeneousDBN(k = 5, changepoints = EquallySpacedChangepoints(100, 2), epsilon = 0.3)
set.seed(607); m_rd <- NonHomogeneousDBN(k = 5, changepoints = cp_random, epsilon = 0.3)
expect_true(identical(m_eq$coefficients, m_rd$coefficients) && identical(m_eq$adjacency, m_rd$adjacency),
            "same seed and number of changepoints: same structure and coefficients whatever the changepoint locations (paired design)")
set.seed(609)
cps <- list(c(15L, 50L), c(30L), c(25L, 70L), c(40L, 80L), c(12L, 90L))
m <- NonHomogeneousDBN(k = 5, changepoints = cps, epsilon = 0.6, max_parents = 2)
expect_true(all(vapply(1:5, function(i) nrow(m$coefficients[[i]]) == length(cps[[i]]) + 1L, logical(1))),
            "every outcome has one coefficient row per its own segment")
N <- 4000
sim <- SimulateData(m, N, 100)
A <- LongToDataArray(sim$data)$D
err <- 0
for (i in 1:5) {
  seg <- SegmentIndexFromChangepoints(cps[[i]], 100)
  for (h in seq_len(max(seg))) {
    tt <- which(seg == h)
    y <- unlist(lapply(tt, function(t) A[, t + 1, i])); Z <- cbind(1, do.call(rbind, lapply(tt, function(t) matrix(A[, t, ], N, 5))))
    est <- lm.fit(Z, y)$coefficients
    err <- max(err, max(abs(est - m$coefficients[[i]][h, ])))
  }
}
expect_true(err < 0.08, sprintf("each outcome switches coefficients at ITS OWN changepoints (max abs coefficient error %.3f)", err))
expect_true(inherits(try(NonHomogeneousDBN(k = 5, changepoints = list(1L, 2L)), silent = TRUE), "try-error"), "list of the wrong length rejected")
expect_true(inherits(try(SimulateData(m, 2, 60), silent = TRUE), "try-error"), "changepoints beyond T rejected")
expect_true(inherits(try(ApplyMARMissingness(sim$data[1:101, ], 0.2, sim$truth), silent = TRUE), "try-error"),
            "parent-driven MAR refuses node-specific changepoints instead of silently using wrong moments")

section("LUME_NH recovers node-specific changepoints (smoke test)")
set.seed(611)
m2 <- NonHomogeneousDBN(k = 3, changepoints = list(c(20L), c(40L), c(30L)), epsilon = 1.5, max_parents = 1)
s2 <- SimulateData(m2, N = 1, T = 60)
fit <- LUME_NH(ApplyMCARMissingness(s2$data, 0.1), epochs = 300, imputation_period = 10, verbose_every = 0)
expect_true(inherits(fit, "lume_fit") && length(fit$posterior[[1]]$changepoints) == 300, "fit on data with node-specific changepoints runs")
