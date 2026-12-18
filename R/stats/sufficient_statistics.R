# Sufficient statistics of the lagged regressions.
#
# Every outcome regression uses the same lagged covariate vector z = (1, x^{t-1}_1, ..., x^{t-1}_k)
# and outcome vector y = x^t, so a single set of cross-products serves all k regressions:
#   ZZ = z z', ZY = z y', YY = y^2 (elementwise), n = number of transitions.
# Statistics are computed once per "unit" (a time point for NH-DBNs, a subject for GH-DBNs) and
# summed over the units of a segment / group only when a partition is proposed or accepted.

# For unit = "subject", `unit_of_sample` (integers 1..U, all used) optionally merges samples into units
# (discrete static profiles, distinct values of a continuous static variable); default: one unit per sample.
UnitSufficientStats <- function(D, unit = c("time", "subject"), unit_of_sample = NULL) {
  unit <- match.arg(unit)
  if (anyNA(D)) stop("Sufficient statistics require a completed (imputed) data array.")
  N <- dim(D)[1]; T <- dim(D)[2] - 1L; k <- dim(D)[3]; p <- k + 1L
  Z <- cbind(1, matrix(D[, 1:T, , drop = FALSE], nrow = N * T, ncol = k))
  Y <- matrix(D[, 2:(T + 1L), , drop = FALSE], nrow = N * T, ncol = k)
  unit_id <- if (unit == "time") rep(seq_len(T), each = N) else {
    u <- if (is.null(unit_of_sample)) seq_len(N) else unit_of_sample
    u[rep(seq_len(N), times = T)]
  }

  zz_a <- rep(seq_len(p), times = p); zz_b <- rep(seq_len(p), each = p)
  zy_a <- rep(seq_len(p), times = k); zy_y <- rep(seq_len(k), each = p)
  list(
    unit = unit, p = p, k = k, n_units = max(unit_id),
    n = as.numeric(rowsum(rep(1, N * T), unit_id)),
    ZZ = rowsum(Z[, zz_a] * Z[, zz_b], unit_id),
    ZY = rowsum(Z[, zy_a] * Y[, zy_y], unit_id),
    YY = rowsum(Y^2, unit_id)
  )
}

# Same as UnitSufficientStats(), but built from only the given PREDICTOR positions `sel_pos` (each in
# 2:(dim(D)[2] - 1), the transition from position p to p+1) instead of every transition 1:T - for a variable
# whose own parameter/structure learning should draw only on genuinely observed time points
# (`restricted_times`), not on transitions synthesised by imputation. `unit = "time"` (DBN/NH: one unit per
# restricted position, summed across all subjects) or `"subject"` (GH: one unit per subject/profile, summed
# across the restricted positions) mirror UnitSufficientStats()'s own two modes exactly. Same shape as the
# unrestricted stats (p, k, n_units, n, ZZ, ZY, YY), so it plugs into AggregateStats() unchanged.
UnitSufficientStatsRestricted <- function(D, unit = c("time", "subject"), unit_of_sample = NULL, sel_pos) {
  unit <- match.arg(unit)
  N <- dim(D)[1]; k <- dim(D)[3]; p <- k + 1L
  Tsub <- length(sel_pos)
  Z <- cbind(1, matrix(D[, sel_pos, , drop = FALSE], nrow = N * Tsub, ncol = k))
  Y <- matrix(D[, sel_pos + 1L, , drop = FALSE], nrow = N * Tsub, ncol = k)
  unit_id <- if (unit == "time") rep(seq_len(Tsub), each = N) else {
    u <- if (is.null(unit_of_sample)) seq_len(N) else unit_of_sample
    u[rep(seq_len(N), times = Tsub)]
  }

  zz_a <- rep(seq_len(p), times = p); zz_b <- rep(seq_len(p), each = p)
  zy_a <- rep(seq_len(p), times = k); zy_y <- rep(seq_len(k), each = p)
  list(
    unit = unit, p = p, k = k, n_units = max(unit_id),
    n = as.numeric(rowsum(rep(1, N * Tsub), unit_id)),
    ZZ = rowsum(Z[, zz_a] * Z[, zz_b], unit_id),
    ZY = rowsum(Z[, zy_a] * Y[, zy_y], unit_id),
    YY = rowsum(Y^2, unit_id)
  )
}

# Sum unit statistics over the units of each segment; `segment` holds labels 1..H, all present.
AggregateStats <- function(us, segment) {
  H <- max(segment)
  p <- us$p; k <- us$k
  n <- as.numeric(rowsum(us$n, segment))
  if (length(n) != H) stop("Segment labels must be consecutive integers 1..H with no empty segment.")
  list(
    H = H, p = p, k = k, n = n,
    ZZ = array(t(rowsum(us$ZZ, segment)), dim = c(p, p, H)),
    ZY = array(t(rowsum(us$ZY, segment)), dim = c(p, k, H)),
    YY = t(rowsum(us$YY, segment))
  )
}

# Statistics of a single unit (subject) as a one-segment aggregate.
UnitStatsAsSegment <- function(us, u) {
  p <- us$p; k <- us$k
  list(H = 1L, p = p, k = k, n = us$n[u],
       ZZ = array(us$ZZ[u, ], dim = c(p, p, 1L)),
       ZY = array(us$ZY[u, ], dim = c(p, k, 1L)),
       YY = matrix(us$YY[u, ], nrow = k, ncol = 1L))
}

SegmentIndexFromChangepoints <- function(changepoints, n_time) {
  1L + findInterval(seq_len(n_time), changepoints)
}

# Cross-product matrix of the design columns `idx` in segment h (always a matrix, also for a single column).
SegmentGram <- function(agg, idx, h) {
  matrix(agg$ZZ[idx, idx, h], nrow = length(idx), ncol = length(idx))
}
