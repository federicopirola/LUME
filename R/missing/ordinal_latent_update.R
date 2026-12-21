# Gibbs update of the latent continuous representation of ordinal variables (Gaussian
# copula formulation). Every entry of an ordinal variable is latent (its exact continuous value is never
# observed); an entry with an observed level is additionally constrained to lie between the current largest
# latent value of the level below and the current smallest latent value of the level above (the level's
# domain is shared across the whole variable, not sample- or time-specific, so these bounds are global).
# A genuinely missing entry (no level observed at all) carries no such bound and is handled by the usual
# ImputeMissingValues() (unbounded Gaussian full conditional).
#
# The full conditional mean and variance are exactly those of MissingFullConditional(); only the sampling
# step changes, from a Gaussian to a Gaussian truncated to the level's current bounds.
#
# Levels are processed in increasing order, and within a level both time parities are updated exactly as
# in ImputeMissingValues() (needed only when self_loop = TRUE, where x^t_i and x^{t+1}_i of the same sample
# are directly dependent). This is a systematic-scan Gibbs sweep: the lower bound of a level always comes
# from the just-finished (fully updated) level below, so every level's sampled values are, by construction,
# at least as large as the final maximum of the level below - the global ordering is maintained exactly,
# for every level pair, after every call. The upper bound is read from the level above before it is itself
# updated (standard sequential Gibbs: later entries see the newest values, not-yet-visited ones see the
# previous sweep's); this affects only mixing, not the validity of the ordering invariant. Levels with no
# observation at all are skipped and do not break the chain (the bound then comes from the nearest level
# that does have observations).
# Returns list(D, cutpoints, cutpoints_upper): cutpoints[[v]] is a length(present) - 1 vector, the boundary (on
# D's current, pre-StandardizeOrdinalColumns scale) separating each pair of consecutive observed levels - exactly
# the `lower` value already computed to bound the next level's sampling (the largest latent of the level below),
# just also recorded rather than discarded. cutpoints_upper[[v]] is the other end of the same gap: the smallest
# latent of the level above after this sweep (>= cutpoints by the ordering invariant). Under a flat prior the
# full conditional of a threshold given the latents is uniform on [cutpoints, cutpoints_upper] (Albert & Chib,
# 1993), which PredictLUME() uses to assign levels to new latent values without favouring the upper level.
ResampleOrdinalLatents <- function(D, info, states, segment_of, prior_mean, prior_var) {
  if (is.null(info)) return(list(D = D, cutpoints = NULL, cutpoints_upper = NULL))
  k <- dim(D)[3]
  children <- lapply(seq_len(k), function(i) which(vapply(states, function(st) i %in% st$parents, logical(1))))
  cutpoints <- list(); cutpoints_upper <- list()
  for (v in names(info)) {
    ord <- info[[v]]
    i <- ord$index
    rank <- ord$rank
    present <- sort(unique(rank[!is.na(rank)]))
    lower <- -Inf
    bounds <- numeric(length(present) - 1L)
    for (jx in seq_along(present)) {
      entries <- which(rank == present[jx], arr.ind = TRUE)
      upper <- if (jx < length(present)) {
        nxt <- which(rank == present[jx + 1L], arr.ind = TRUE)
        min(D[cbind(nxt[, 1], nxt[, 2], i)])
      } else Inf
      pos <- entries[, 2]
      for (parity in 0:1) {
        sel <- (pos - 1L) %% 2L == parity
        if (!any(sel)) next
        s <- entries[sel, 1]; t <- pos[sel] - 1L
        fc <- MissingFullConditional(D, i, s, t, states, children[[i]], segment_of, prior_mean, prior_var)
        D[cbind(s, t + 1L, i)] <- RTruncNorm(fc$mean, sqrt(fc$var), lower, upper)
      }
      lower <- max(D[cbind(entries[, 1], entries[, 2], i)])
      if (jx < length(present)) bounds[jx] <- lower
    }
    cutpoints[[v]] <- bounds
    cutpoints_upper[[v]] <- vapply(seq_along(present)[-1], function(jx) {
      min(D[cbind(which(rank == present[jx], arr.ind = TRUE), i)])
    }, numeric(1))
  }
  list(D = D, cutpoints = cutpoints, cutpoints_upper = cutpoints_upper)
}

# The latent scale of an ordinal variable is identified only up to location and scale (any increasing
# affine transform of its latent values preserves every ordering constraint), so after every update it is
# standardised to mean 0, variance 1 - all entries, both those with an observed level and the genuinely
# missing ones.
# Returns list(D, mean, sd): the mean/sd actually used this call (one named entry per ordinal variable), so a
# cutpoint or latent value from this block's pre-standardization scale can be mapped onto the post-
# standardization scale completed_data is reported on, i.e. (x - mean) / sd.
StandardizeOrdinalColumns <- function(D, info) {
  if (is.null(info)) return(list(D = D, mean = NULL, sd = NULL))
  m <- numeric(length(info)); s <- numeric(length(info))
  names(m) <- names(info); names(s) <- names(info)
  for (v in names(info)) {
    ord <- info[[v]]
    x <- D[, , ord$index]
    m[v] <- mean(x); s[v] <- sd(x)
    D[, , ord$index] <- (x - m[v]) / s[v]
  }
  list(D = D, mean = m, sd = s)
}
