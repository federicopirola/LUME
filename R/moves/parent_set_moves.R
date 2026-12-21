# Metropolis-Hastings update of the parent set of one outcome, based on the collapsed marginal
# likelihood. Moves: edge addition, deletion, exchange.
# When the coefficients are globally coupled, a new global mean vector mu* is proposed jointly
# from its full conditional under the proposed parent set.
#
# With an expert structure prior forbidden edges are never candidates and
# mandatory (fixed) edges are always in the parent set; moves act only on the uncertain edges.
#
# The move type is drawn uniformly among the moves that are feasible in the current state and the
# Hastings ratio accounts for the number of feasible moves in the proposed state, so the kernel is
# exactly reversible also at the boundaries (no uncertain parent, all uncertain edges included,
# fan-in limit). When all three moves are feasible the ratio is:
#   addition (K - n)/(n + 1),  deletion n/(K - n + 1),  exchange 1
# with K the number of uncertain edges and n the number of included uncertain edges

CandidateParents <- function(outcome, ctx) {
  if (ctx$self_loop) seq_len(ctx$k) else setdiff(seq_len(ctx$k), outcome)
}

ParentMoveAvailability <- function(n_parents, n_candidates, max_parents) {
  c(add = n_parents < min(n_candidates, max_parents),
    delete = n_parents >= 1,
    exchange = n_parents >= 1 && n_parents < n_candidates)
}

# `candidates`: uncertain candidate parents; `fixed`: mandatory parents (always included, count towards the fan-in).
ProposeParentSet <- function(parents, candidates, max_parents, fixed = integer(0)) {
  K <- length(candidates)
  free <- setdiff(parents, fixed)
  n <- length(free)
  cap <- max_parents - length(fixed)
  avail <- ParentMoveAvailability(n, K, cap)
  if (!any(avail)) return(NULL)
  move <- sample(names(avail)[avail], 1)
  non_parents <- setdiff(candidates, free)
  pick <- function(x) x[sample.int(length(x), 1)]
  free_star <- switch(move,
    add = c(free, pick(non_parents)),
    delete = setdiff(free, pick(free)),
    exchange = c(setdiff(free, pick(free)), pick(non_parents)))
  n_moves <- sum(avail)
  n_moves_star <- sum(ParentMoveAvailability(length(free_star), K, cap))
  log_hr <- switch(move,
    add = log(n_moves) + log(K - n) - log(n_moves_star) - log(n + 1),
    delete = log(n_moves) + log(n) - log(n_moves_star) - log(K - n + 1),
    exchange = log(n_moves) - log(n_moves_star))
  list(parents = as.integer(sort(c(fixed, free_star))), log_hr = log_hr, move = move)
}

# Initial parent set of an outcome, coherent with the structure prior.
# Poisson prior: random cardinality between 0 and the fan-in. Expert priors: all mandatory edges plus
# every uncertain edge included with its prior probability.
InitialParents <- function(outcome, ctx) {
  status <- ctx$edge_status[[outcome]]
  if (UsesExpertScores(ctx)) {
    u <- status$uncertain
    inc <- u[runif(length(u)) < ctx$edge_prob[outcome, u]]
    cap <- ctx$max_parents - length(status$fixed)
    if (length(inc) > cap) inc <- inc[sample.int(length(inc), cap)]
    return(as.integer(sort(c(status$fixed, inc))))
  }
  cand <- status$uncertain
  n0 <- sample.int(min(ctx$max_parents, length(cand)) + 1L, 1L) - 1L
  as.integer(sort(cand[sample.int(length(cand), n0)]))
}

UpdateParentSet <- function(state, outcome, agg, ctx) {
  status <- ctx$edge_status[[outcome]]
  prop <- ProposeParentSet(state$parents, status$uncertain, ctx$max_parents, status$fixed)
  if (is.null(prop)) return(state)
  idx <- c(1L, state$parents + 1L)
  idx_star <- c(1L, prop$parents + 1L)
  mu <- state$mu[idx]

  log_ratio <- prop$log_hr +
    LogStructurePrior(prop$parents, outcome, ctx) - LogStructurePrior(state$parents, outcome, ctx)

  if (ctx$coupling) {
    # Auxiliary noise variance drawn under the CURRENT structure and mu (coefficients integrated out). It is
    # held fixed during the move: the proposal of mu* and the reverse proposal of mu are conditional on it, so
    # the likelihoods in the acceptance ratio must be conditional on it too. It replaces state$sigma2 whether
    # or not the move is accepted.
    state$sigma2 <- SampleSigma2(agg, outcome, idx, mu, state$delta2, ctx$a_sigma, ctx$b_sigma)
    post <- MuPosterior(agg, outcome, idx, state$sigma2, state$delta2, ctx$mu_prior_mean, ctx$mu_prior_cov)
    post_star <- MuPosterior(agg, outcome, idx_star, state$sigma2, state$delta2, ctx$mu_prior_mean, ctx$mu_prior_cov)
    mu_star <- SampleMu(post_star)
    log_ratio <- log_ratio +
      LogMuPriorDensity(mu_star, idx_star, ctx$mu_prior_mean, ctx$mu_prior_cov) -
      LogMuPriorDensity(mu, idx, ctx$mu_prior_mean, ctx$mu_prior_cov) +
      LogMuPosteriorDensity(mu, post) - LogMuPosteriorDensity(mu_star, post_star) +
      LogLikelihoodGivenSigma(agg, outcome, idx_star, mu_star, state$sigma2, state$delta2) -
      LogLikelihoodGivenSigma(agg, outcome, idx, mu, state$sigma2, state$delta2)
  } else {
    # Uncoupled: mu is fixed at zero and nothing is proposed conditionally on sigma2, so sigma2 stays
    # integrated out.
    mu_star <- numeric(length(idx_star))
    log_ratio <- log_ratio +
      LogMarginalLikelihood(agg, outcome, idx_star, mu_star, state$delta2, ctx$a_sigma, ctx$b_sigma) -
      LogMarginalLikelihood(agg, outcome, idx, mu, state$delta2, ctx$a_sigma, ctx$b_sigma)
  }

  if (log(runif(1)) < log_ratio) {
    state$parents <- prop$parents
    state$mu <- numeric(ctx$p)
    state$mu[idx_star] <- mu_star
  }
  state
}
