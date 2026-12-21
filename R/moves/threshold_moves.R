# Metropolis-Hastings update of the threshold set of a continuous static grouping.
# The moves are the birth / death / reallocation moves of the changepoint sets, acting on the ordered distinct
# values of the static variable. In contrast to changepoints, the partition is shared by all outcome
# regressions, so the target is the sum over outcomes of the collapsed marginal likelihoods (evaluated at
# the current mu_i, delta2_i and parent sets) plus the log prior of the threshold set.

# `restricted_us` (optional, length k, NULL for every outcome by default): a restricted outcome's own term
# is computed from THIS smaller, restricted sufficient-statistics object (re-aggregated under whichever
# threshold set is currently being evaluated), instead of the shared `unit_stats` - see GroupCandidateScores()
# for the same pattern in the discrete-grouping case.
ThresholdLogPosterior <- function(thresholds, unit_stats, states, sg, ctx, restricted_us = NULL) {
  agg <- AggregateStats(unit_stats, SegmentIndexFromChangepoints(thresholds, sg$n_units))
  ll <- 0
  for (i in seq_along(states)) {
    st <- states[[i]]
    idx <- c(1L, st$parents + 1L)
    usr <- if (is.null(restricted_us)) NULL else restricted_us[[i]]
    agg_i <- if (is.null(usr)) agg else AggregateStats(usr, SegmentIndexFromChangepoints(thresholds, sg$n_units))
    ll <- ll + LogMarginalLikelihood(agg_i, i, idx, st$mu[idx], st$delta2, ctx$a_sigma, ctx$b_sigma)
  }
  ll + LogThresholdPrior(thresholds, sg)
}

# Returns list(thresholds, changed). After a change the caller re-aggregates the statistics and resamples mu.
UpdateThresholds <- function(thresholds, unit_stats, states, sg, ctx, restricted_us = NULL) {
  prop <- ProposeChangepoints(thresholds, sg$n_units, sg$max_thresholds, sg$positions)
  if (is.null(prop)) return(list(thresholds = thresholds, changed = FALSE))
  log_ratio <- prop$log_hr +
    ThresholdLogPosterior(prop$changepoints, unit_stats, states, sg, ctx, restricted_us) -
    ThresholdLogPosterior(thresholds, unit_stats, states, sg, ctx, restricted_us)
  if (log(runif(1)) < log_ratio) list(thresholds = prop$changepoints, changed = TRUE)
  else list(thresholds = thresholds, changed = FALSE)
}
