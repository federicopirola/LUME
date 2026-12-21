# Metropolis-Hastings update of the changepoint set of one outcome (NH-DBNs),
# based on the collapsed marginal likelihood. Moves: birth, death, reallocation.
# A changepoint at position t (2 <= t <= T) starts a new segment at transition t. Segment
# statistics are re-aggregated from the per-time statistics, never from the raw data.

ChangepointMoveAvailability <- function(n_changepoints, n_positions, max_changepoints) {
  c(birth = n_changepoints < min(n_positions, max_changepoints),
    death = n_changepoints >= 1,
    reallocate = n_changepoints >= 1)
}

# `positions`: locations at which a changepoint may be placed (default: all of 2..n_time). The same moves
# are used for the thresholds of continuous static variables, with the distinct values as "time points".
ProposeChangepoints <- function(changepoints, n_time, max_changepoints, positions = 2:n_time) {
  P <- length(positions)
  n <- length(changepoints)
  avail <- ChangepointMoveAvailability(n, P, max_changepoints)
  if (!any(avail)) return(NULL)
  move <- sample(names(avail)[avail], 1)
  pick <- function(x) x[sample.int(length(x), 1)]
  if (move == "birth") {
    star <- sort(c(changepoints, pick(setdiff(positions, changepoints))))
  } else if (move == "death") {
    star <- setdiff(changepoints, pick(changepoints))
  } else {
    j <- sample.int(n, 1)
    left <- if (j > 1) changepoints[j - 1] else 1L
    right <- if (j < n) changepoints[j + 1] else n_time + 1L
    free <- if (right - left < 2L) integer(0) else setdiff(intersect(seq.int(left + 1L, right - 1L), positions), changepoints[j])
    if (length(free) == 0) return(NULL)
    star <- sort(c(changepoints[-j], pick(free)))
  }
  n_moves <- sum(avail)
  n_moves_star <- sum(ChangepointMoveAvailability(length(star), P, max_changepoints))
  log_hr <- switch(move,
    birth = log(n_moves) + log(P - n) - log(n_moves_star) - log(n + 1),
    death = log(n_moves) + log(n) - log(n_moves_star) - log(P - n + 1),
    reallocate = 0)
  list(changepoints = as.integer(star), log_hr = log_hr, move = move)
}

# Returns the (possibly updated) state together with the segment statistics of the retained segmentation.
UpdateChangepoints <- function(state, outcome, agg, unit_stats, ctx) {
  prop <- ProposeChangepoints(state$changepoints, ctx$n_time, ctx$max_changepoints)
  if (is.null(prop)) return(list(state = state, agg = agg))
  idx <- c(1L, state$parents + 1L)
  mu <- state$mu[idx]
  agg_star <- AggregateStats(unit_stats, SegmentIndexFromChangepoints(prop$changepoints, ctx$n_time))

  log_ratio <- prop$log_hr +
    LogChangepointPrior(length(prop$changepoints), ctx$n_time, ctx$rho, ctx$max_changepoints) -
    LogChangepointPrior(length(state$changepoints), ctx$n_time, ctx$rho, ctx$max_changepoints)

  if (ctx$coupling) {
    # Auxiliary noise variance drawn under the current segmentation and held fixed during the move (see
    # UpdateParentSet).
    state$sigma2 <- SampleSigma2(agg, outcome, idx, mu, state$delta2, ctx$a_sigma, ctx$b_sigma)
    post <- MuPosterior(agg, outcome, idx, state$sigma2, state$delta2, ctx$mu_prior_mean, ctx$mu_prior_cov)
    post_star <- MuPosterior(agg_star, outcome, idx, state$sigma2, state$delta2, ctx$mu_prior_mean, ctx$mu_prior_cov)
    mu_star <- SampleMu(post_star)
    log_ratio <- log_ratio +
      LogMuPriorDensity(mu_star, idx, ctx$mu_prior_mean, ctx$mu_prior_cov) -
      LogMuPriorDensity(mu, idx, ctx$mu_prior_mean, ctx$mu_prior_cov) +
      LogMuPosteriorDensity(mu, post) - LogMuPosteriorDensity(mu_star, post_star) +
      LogLikelihoodGivenSigma(agg_star, outcome, idx, mu_star, state$sigma2, state$delta2) -
      LogLikelihoodGivenSigma(agg, outcome, idx, mu, state$sigma2, state$delta2)
  } else {
    mu_star <- mu
    log_ratio <- log_ratio +
      LogMarginalLikelihood(agg_star, outcome, idx, mu_star, state$delta2, ctx$a_sigma, ctx$b_sigma) -
      LogMarginalLikelihood(agg, outcome, idx, mu, state$delta2, ctx$a_sigma, ctx$b_sigma)
  }

  if (log(runif(1)) < log_ratio) {
    state$changepoints <- prop$changepoints
    state$mu[idx] <- mu_star
    return(list(state = state, agg = agg_star))
  }
  list(state = state, agg = agg)
}
