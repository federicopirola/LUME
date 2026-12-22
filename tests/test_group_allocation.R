section("Group allocation prior and collapsed Gibbs scores")
set.seed(3)
N <- 6
allocs <- as.matrix(expand.grid(rep(list(1:4), N)))
sum_by_G <- sapply(1:4, function(G) {
  ok <- apply(allocs, 1, function(v) length(unique(v)) == G && max(v) == G)
  # labelled allocations onto exactly G labels 1..G, all non-empty
  total <- 0
  for (r in which(ok)) {
    sizes <- tabulate(allocs[r, ], G)
    total <- total + exp(LogGroupAllocationPrior(sizes, 1) - (G * log(1) - lgamma(G + 1)))
  }
  total
})
expect_close(sum_by_G, rep(1, 4), 1e-9, "p(v | G) sums to one over all non-empty labelled allocations")

k <- 3; n_time <- 5
D <- array(rnorm(N * (n_time + 1) * k), c(N, n_time + 1, k))
us <- UnitSufficientStats(D, "subject")
ctx <- list(a_sigma = 0.01, b_sigma = 0.01, lambda_groups = 0.5, p = k + 1, k = k)
states <- list(list(parents = c(2L), mu = c(0, 0.3, 0, 0), delta2 = 0.8),
               list(parents = integer(0), mu = numeric(4), delta2 = 1.4),
               list(parents = c(1L, 2L), mu = c(0.1, 0.2, -0.2, 0), delta2 = 0.5))
v <- c(1, 1, 2, 2, 3, 3); s <- 3
res <- GroupCandidateScores(v, s, us, states, ctx)
brute <- sapply(seq_along(res$score), function(cand) {
  vv <- v; others <- setdiff(seq_len(N), s)
  labels <- sort(unique(v[others])); vv <- match(v, labels); vv[s] <- cand
  agg <- AggregateStats(us, vv)
  ll <- sum(sapply(1:k, function(i) {
    idx <- c(1L, states[[i]]$parents + 1L)
    LogMarginalLikelihood(agg, i, idx, states[[i]]$mu[idx], states[[i]]$delta2, ctx$a_sigma, ctx$b_sigma)
  }))
  # labelled prior (G! labellings) and probability of picking s from the candidate, 1 / (groups x size of its group)
  ll + LogGroupAllocationPrior(tabulate(vv, max(vv)), ctx$lambda_groups) + lgamma(max(vv) + 1) -
    log(max(vv)) - log(sum(vv == vv[s]))
})
expect_close(res$score, brute, 1e-8, "candidate scores equal full recomputation of the collapsed posterior")

# --- default weights in closed form, up to a common constant -----------------------------------------------------
G <- length(unique(v[-s]))
log_lik <- sapply(seq_along(res$score), function(cand) {
  vv <- match(v, sort(unique(v[-s]))); vv[s] <- cand
  agg <- AggregateStats(us, vv)
  sum(sapply(1:k, function(i) {
    idx <- c(1L, states[[i]]$parents + 1L)
    LogMarginalLikelihood(agg, i, idx, states[[i]]$mu[idx], states[[i]]$delta2, ctx$a_sigma, ctx$b_sigma)
  }))
})
closed <- c(rep(dpois(G, ctx$lambda_groups, log = TRUE) + log((length(v) - G) / G), G),
            dpois(G + 1, ctx$lambda_groups, log = TRUE) + log(G))
prior_part <- res$score - log_lik
expect_close(prior_part - prior_part[1], closed - closed[1], 1e-8,
             "default weights: p(G) (N - G) / G for an existing group, p(G + 1) G for a new one")

# --- prior_replicate: tempers the group allocation prior for a shared parameter across many regressions --------
section("prior_replicate: replicates LogGroupAllocationPrior as a whole (no data-dependent sign issue here)")
expect_true(is.null(ctx$prior_replicate), "ctx$prior_replicate defaults to NULL (treated as 1, i.e. untempered) when not set")
ctx_rep3 <- modifyList(ctx, list(prior_replicate = 3L))
res_rep1 <- GroupCandidateScores(v, s, us, states, ctx)
res_rep3 <- GroupCandidateScores(v, s, us, states, ctx_rep3)
loglik_only <- res_rep1$score - sapply(seq_along(res_rep1$score), function(cand) {
  vv <- v; others <- setdiff(seq_len(N), s)
  labels <- sort(unique(v[others])); vv <- match(v, labels); vv[s] <- cand
  LogGroupAllocationPrior(tabulate(vv, max(vv)), ctx$lambda_groups)
})
prior_only <- res_rep1$score - loglik_only
expect_close(res_rep3$score, loglik_only + 3 * prior_only, 1e-8,
             "prior_replicate=3 multiplies the WHOLE LogGroupAllocationPrior term, leaving the pooled likelihood untouched")

# LUME_GH: prior_replicate must be a single positive integer when supplied.
set.seed(51)
sim_gh <- SimulateData(HomogeneousDBN(k = 4, max_parents = 2, coef_range = c(0.3, 1)), N = 20, T = 4)
bad_replicate_gh <- function(val) tryCatch({ LUME_GH(sim_gh$data, prior_replicate = val, epochs = 1, verbose_every = 0); FALSE },
                                          error = function(e) TRUE)
expect_true(bad_replicate_gh(2.5), "LUME_GH: a non-integer prior_replicate is rejected")
expect_true(bad_replicate_gh(0), "LUME_GH: a non-positive prior_replicate is rejected")
expect_true(bad_replicate_gh(c(1L, 2L)), "LUME_GH: a non-scalar prior_replicate is rejected")

