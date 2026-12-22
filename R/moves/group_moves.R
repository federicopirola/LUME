# Collapsed Gibbs update of the data allocation vector of GH-DBNs (after
# Nobile & Fearnside-style reassignment): one group is drawn uniformly, then one of its members;
# that sample is removed (dropping its group if it was a singleton) and re-assigned to one of the
# remaining groups or to a new group with probabilities given by the collapsed marginal likelihood
# of all outcome regressions plus the prior on (G, v).
#
# Candidate weights. With G groups and group sizes computed after removing s, N samples and p(G) the Poisson prior,
# the default weights are, up to a common factor,
#   existing group:  p(D | v) p(G) (N - G) / G
#   new group:       p(D | v) p(G + 1) G
# They are obtained as (prior of the candidate over labelled allocation vectors) x (probability of picking s again
# from the candidate, 1 / (number of groups x size of the group of s)), so the move leaves the posterior exactly
# invariant. `ctx$uniform_sample_selection = TRUE` draws s uniformly among all samples instead (no selection term);
# `ctx$labelled_allocation_prior = FALSE` evaluates the prior once per partition, without its G! labellings.
#
# Only the two groups affected by the reassignment change, so candidate scores reuse the cached
# per-group terms (log det, quad) and re-evaluate a single group per candidate and outcome.
#
# `ctx$prior_replicate` (positive integer, default 1): the allocation vector v is a single parameter
# shared by every outcome regression, so `loglik` above sums one marginal-likelihood term per
# regression while `LogGroupAllocationPrior` is evaluated once - the same shared-parameter/pooled-
# likelihood imbalance as the continuous static-grouping threshold set (see R/stats/static_grouping.R).
# Unlike that threshold prior, `LogGroupAllocationPrior` is a function of the group sizes only (no
# per-unit or data-dependent term), so, unlike the gap-based "exponential" prior, it is always safe to
# replicate as a whole.

# Log posterior score of every candidate allocation of sample s (existing groups after its removal,
# plus a new group): collapsed marginal likelihood summed over outcomes + prior on (G, v).
#
# `restricted_us` (optional, length k, NULL for every outcome by default): for an outcome flagged via
# `restricted_times`, its own term in the summed loglik below is drawn from THIS smaller, restricted
# sufficient-statistics object (built only from its genuinely observed time point(s), see
# UnitSufficientStatsRestricted()) instead of the shared `unit_stats` - so a restricted outcome's
# contribution to the shared allocation decision is, like its own parameter/structure updates, based only
# on real data. Every other outcome's term, and the candidate enumeration itself, is unaffected.
GroupCandidateScores <- function(v, s, unit_stats, states, ctx, restricted_us = NULL) {
  us <- unit_stats
  p <- us$p; k <- us$k
  G <- max(v)
  agg <- AggregateStats(us, v)
  g <- v[s]
  s_ZZ <- matrix(us$ZZ[s, ], p, p); s_ZY <- matrix(us$ZY[s, ], p, k); s_YY <- us$YY[s, ]

  sizes <- tabulate(v, G)
  sizes[g] <- sizes[g] - 1L
  agg$ZZ[, , g] <- agg$ZZ[, , g] - s_ZZ
  agg$ZY[, , g] <- agg$ZY[, , g] - s_ZY
  agg$YY[, g] <- agg$YY[, g] - s_YY
  keep <- which(sizes > 0)
  G_minus <- length(keep)
  n_total <- sum(us$n)

  # Same leave-s-out aggregate, computed once per RESTRICTED outcome from its own (smaller) statistics.
  agg_r <- vector("list", k); s_ZZ_r <- vector("list", k); s_ZY_r <- vector("list", k)
  s_YY_r <- vector("list", k); n_total_r <- vector("list", k)
  if (!is.null(restricted_us)) {
    for (i in seq_len(k)) {
      usr <- restricted_us[[i]]
      if (is.null(usr)) next
      aggr <- AggregateStats(usr, v)
      s_ZZ_r[[i]] <- matrix(usr$ZZ[s, ], p, p); s_ZY_r[[i]] <- matrix(usr$ZY[s, ], p, k); s_YY_r[[i]] <- usr$YY[s, ]
      aggr$ZZ[, , g] <- aggr$ZZ[, , g] - s_ZZ_r[[i]]
      aggr$ZY[, , g] <- aggr$ZY[, , g] - s_ZY_r[[i]]
      aggr$YY[, g] <- aggr$YY[, g] - s_YY_r[[i]]
      agg_r[[i]] <- aggr
      n_total_r[[i]] <- sum(usr$n)
    }
  }

  loglik <- numeric(G_minus + 1)
  for (i in seq_len(k)) {
    st <- states[[i]]
    idx <- c(1L, st$parents + 1L)
    mu <- st$mu[idx]
    m <- length(idx)
    restricted_i <- !is.null(agg_r[[i]])
    agg_i <- if (restricted_i) agg_r[[i]] else agg
    s_ZZ_i <- if (restricted_i) s_ZZ_r[[i]] else s_ZZ
    s_ZY_i <- if (restricted_i) s_ZY_r[[i]] else s_ZY
    s_YY_i <- if (restricted_i) s_YY_r[[i]] else s_YY
    n_i <- if (restricted_i) n_total_r[[i]] else n_total
    sZZ <- matrix(s_ZZ_i[idx, idx], m, m); sZY <- s_ZY_i[idx, i]; sYY <- s_YY_i[i]
    t_keep <- vapply(keep, function(h) {
      SegmentMarginalTerms(SegmentGram(agg_i, idx, h), agg_i$ZY[idx, i, h], agg_i$YY[i, h], mu, st$delta2)
    }, numeric(2))
    dim(t_keep) <- c(2L, G_minus)
    total_logdet <- sum(t_keep[1, ]); total_quad <- sum(t_keep[2, ])
    for (j in seq_len(G_minus)) {
      h <- keep[j]
      t_new <- SegmentMarginalTerms(SegmentGram(agg_i, idx, h) + sZZ, agg_i$ZY[idx, i, h] + sZY,
                                    agg_i$YY[i, h] + sYY, mu, st$delta2)
      loglik[j] <- loglik[j] + LogMarginalFromTerms(n_i, total_logdet - t_keep[1, j] + t_new[1],
                                                    total_quad - t_keep[2, j] + t_new[2], ctx$a_sigma, ctx$b_sigma)
    }
    t_alone <- SegmentMarginalTerms(sZZ, sZY, sYY, mu, st$delta2)
    loglik[G_minus + 1] <- loglik[G_minus + 1] +
      LogMarginalFromTerms(n_i, total_logdet + t_alone[1], total_quad + t_alone[2], ctx$a_sigma, ctx$b_sigma)
  }

  sizes_kept <- sizes[keep]
  replicate <- if (is.null(ctx$prior_replicate)) 1L else ctx$prior_replicate
  labelled <- !isFALSE(ctx$labelled_allocation_prior)
  pick_by_group <- !isTRUE(ctx$uniform_sample_selection)
  log_prior <- vapply(seq_len(G_minus + 1), function(j) {
    sz <- if (j <= G_minus) replace(sizes_kept, j, sizes_kept[j] + 1L) else c(sizes_kept, 1L)
    n_groups <- length(sz)
    value <- replicate * LogGroupAllocationPrior(sz, ctx$lambda_groups)
    # the prior is normalised over labelled allocation vectors and a partition into G groups has G! labellings
    if (labelled) value <- value + lgamma(n_groups + 1)
    # s was picked by drawing a group and then one of its members, a choice that depends on the allocation
    if (pick_by_group) value <- value - log(n_groups) - log(if (j <= G_minus) sz[j] else 1L)
    value
  }, numeric(1))
  list(score = loglik + log_prior, keep = keep)
}

UpdateGroupAllocation <- function(v, unit_stats, states, ctx, restricted_us = NULL) {
  G <- max(v)
  if (isTRUE(ctx$uniform_sample_selection)) {
    s <- sample.int(length(v), 1)
  } else {
    g <- sample.int(G, 1)
    members <- which(v == g)
    s <- members[sample.int(length(members), 1)]
  }
  cand <- GroupCandidateScores(v, s, unit_stats, states, ctx, restricted_us)
  w <- cand$score
  choice <- sample.int(length(w), 1, prob = exp(w - max(w)))

  relabel <- integer(G); relabel[cand$keep] <- seq_along(cand$keep)
  v_new <- relabel[v]
  v_new[s] <- choice
  agg_new <- AggregateStats(unit_stats, v_new)
  restricted_agg_new <- if (is.null(restricted_us)) NULL else
    lapply(restricted_us, function(usr) if (is.null(usr)) NULL else AggregateStats(usr, v_new))
  states <- ResampleGroupParameters(states, agg_new, ctx, restricted_agg_new)
  list(v = v_new, agg = agg_new, states = states)
}

# After a change of the allocation vector the shared mean vectors are resampled from their full
# conditional and the group-specific coefficient matrices are reset to the new number of groups.
# `restricted_agg` (optional, length k): a restricted outcome's mu is resampled from its OWN aggregate
# (same partition, restricted statistics) instead of the shared one, consistent with GroupCandidateScores().
ResampleGroupParameters <- function(states, agg, ctx, restricted_agg = NULL) {
  for (i in seq_along(states)) {
    st <- states[[i]]
    idx <- c(1L, st$parents + 1L)
    agg_i <- if (!is.null(restricted_agg) && !is.null(restricted_agg[[i]])) restricted_agg[[i]] else agg
    if (ctx$coupling) {
      # The grouping was updated with sigma2 integrated out: redraw it under the new grouping before mu is
      # sampled conditionally on it.
      st$sigma2 <- SampleSigma2(agg_i, i, idx, st$mu[idx], st$delta2, ctx$a_sigma, ctx$b_sigma)
      post <- MuPosterior(agg_i, i, idx, st$sigma2, st$delta2, ctx$mu_prior_mean, ctx$mu_prior_cov)
      st$mu <- numeric(ctx$p)
      st$mu[idx] <- SampleMu(post)
    }
    st$beta <- matrix(0, nrow = agg_i$H, ncol = ctx$p)
    states[[i]] <- st
  }
  states
}
