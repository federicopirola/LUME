# Grouping of samples by static variables: an alternative to the latent allocation of GH-DBNs.
#
# Discrete static variables: every observed combination of levels (profile) is a unit and the latent
#   group allocation is defined over profiles instead of samples (same collapsed Gibbs update as GH-DBNs).
# Continuous static variable: the distinct observed values z_(1) < ... < z_(M) are the units and the groups are
#   intervals (-Inf, phi_1], (phi_1, phi_2], ..., (phi_P, Inf) defined by thresholds phi placed at observed values.
#   A threshold at z_(m) separates the samples with Z <= z_(m) from those above it; z_(M) is not a candidate
#   (it would leave an empty group).
#
# Prior on the threshold set. Since all thresholds in the gap (z_(m), z_(m+1)] give the same partition,
# a threshold process with independent inclusion per candidate is used, log P(S) = sum_{m in S} log_odds[m] + const:
#   "exponential":         thresholds follow a Poisson process of rate lambda on [L, U] (independent Exponential
#                          distances); a candidate at z_(m) is present iff the gap to the next observed value
#                          contains a threshold, q_m = 1 - exp(-lambda g_m), g_m = min(z_(m+1), U) - z_(m);
#                          log-odds log(exp(lambda g_m) - 1). Actual distances matter: candidates before large
#                          gaps are more probable a priori.
#   "geometric":           only the order matters, every candidate has the same inclusion probability rho
#                          (Geometric distances, as for changepoint sets); log-odds log(rho / (1 - rho)).
#   "exponential+poisson": the exponential prior above, additionally multiplied by a Poisson(lambda_count) penalty
#                          on the TOTAL number of thresholds |S|. The exponential/geometric priors alone give every
#                          extra threshold roughly the same marginal (log-)cost regardless of how many are already
#                          present; on real (irregularly spaced) data the likelihood alone can then push |S| towards
#                          max_thresholds. The Poisson ratio P(k+1)/P(k) = lambda_count/(k+1) shrinks as k grows, so
#                          this penalty gets STEEPER with more thresholds already present - discouraging many groups
#                          more than either prior alone, without a hard cap (large enough evidence can still
#                          overcome it, unlike max_thresholds).
#
# `prior_replicate`: the threshold set is a single parameter shared by every outcome regression (all of them
# vote on the same partition), so its marginal-likelihood contribution to a birth/death/reallocation move is a
# SUM of per-regression log Bayes factors, while the prior above is evaluated once. Unlike the parent-set and
# changepoint priors - which are per-regression and so already compete 1:1 against their own regression's
# likelihood - a single evaluation of the threshold prior is easily overwhelmed once many regressions share it,
# especially if their residuals are not fully independent given the parents (plausible for physiologically
# coupled variables). `prior_replicate` (a positive integer, default: number of fitted variables) tempers this
# by replicating the part of the prior that is a genuine, sign-stable penalty on the NUMBER of thresholds -
# the geometric prior's flat per-candidate cost, and "exponential+poisson"'s Poisson(lambda_count) term - `k`
# times. It deliberately does NOT scale the gap-based "exponential" log-odds themselves: those are candidate-
# specific and can be positive (a threshold right before an unusually large gap is genuinely likely under the
# Poisson-process story), so replicating them sharpens whichever placement the data already favours rather than
# discouraging thresholds - empirically it makes plain "exponential" over-fragment MORE, not less. As a result
# `prior_replicate` only has an effect together with "geometric" or "exponential+poisson"; it is a no-op (with
# a warning if set explicitly) under plain "exponential".
# The number of thresholds is limited to `max_thresholds`, and every group must contain at least `min_group_size`
# samples (prior mass zero otherwise): the gap-based prior does not look at group sizes, so without this an
# extreme static value after a wide gap could be cut off as a group of its own. Candidates that can never satisfy
# the constraint are removed.

# `spec` = list(static, variables, type, sample_id, bounds, threshold_prior, lambda_threshold, lambda_count,
#               rho_threshold, max_thresholds, min_group_size, prior_replicate)
PrepareStaticGrouping <- function(spec, samples) {
  st <- spec$static
  vars <- spec$variables
  if (!is.data.frame(st)) stop("`static` must be a data.frame with one row per sample.")
  if (!spec$sample_id %in% names(st)) stop("`static` must contain the sample identifier column '", spec$sample_id, "'.")
  if (!all(vars %in% names(st))) stop("Static variables not found in `static`: ", paste(setdiff(vars, names(st)), collapse = ", "))
  if (anyDuplicated(st[[spec$sample_id]])) stop("`static` must have one row per sample.")
  row <- match(samples, st[[spec$sample_id]])
  if (anyNA(row)) stop("`static` has no row for sample(s): ", paste(head(samples[is.na(row)], 5), collapse = ", "))
  st <- st[row, , drop = FALSE]
  if (anyNA(st[vars])) stop("Static variables must not contain missing values.")

  if (spec$type == "discrete") {
    key <- do.call(paste, c(lapply(st[vars], as.character), sep = "\r"))
    ukey <- unique(key)
    return(list(kind = "discrete", variables = vars, units = st[match(ukey, key), vars, drop = FALSE],
                unit_of_sample = match(key, ukey), n_units = length(ukey)))
  }

  if (length(vars) != 1) stop("A continuous static grouping uses exactly one variable.")
  z <- st[[vars]]
  if (!is.numeric(z)) stop("The continuous static variable must be numeric.")
  values <- sort(unique(z))
  M <- length(values)
  if (M < 2) stop("The static variable has a single distinct value.")
  bounds <- if (is.null(spec$bounds)) range(values) else spec$bounds
  if (length(bounds) != 2 || !(bounds[1] < bounds[2])) stop("`threshold_bounds` must be c(lower, upper) with lower < upper.")
  m <- which(seq_len(M) < M & values >= bounds[1] & values < bounds[2])
  if (length(m) == 0) stop("No observed value lies inside the threshold bounds.")
  if (spec$threshold_prior %in% c("exponential", "exponential+poisson")) {
    lambda <- if (is.null(spec$lambda_threshold)) 1 / diff(bounds) else spec$lambda_threshold
    gap <- pmin(values[m + 1], bounds[2]) - values[m]
    log_odds <- log(expm1(lambda * gap))
  } else {
    rho <- if (is.null(spec$rho_threshold)) 1 / length(m) else spec$rho_threshold
    if (!(rho > 0 && rho < 1)) stop("`rho_threshold` must lie in (0, 1).")
    log_odds <- rep(log(rho / (1 - rho)), length(m))
  }
  unit_n <- tabulate(match(z, values), nbins = M)
  n_below <- cumsum(unit_n)[m]
  feasible <- n_below >= spec$min_group_size & (length(z) - n_below) >= spec$min_group_size
  if (!any(feasible)) stop("No threshold leaves at least min_group_size = ", spec$min_group_size, " samples on both sides.")
  m <- m[feasible]; log_odds <- log_odds[feasible]
  full <- rep(NA_real_, M); full[m + 1L] <- log_odds
  lambda_count <- if (is.null(spec$lambda_count)) 1 else spec$lambda_count
  prior_replicate <- if (is.null(spec$prior_replicate)) 1L else spec$prior_replicate
  list(kind = "continuous", variables = vars, values = values, unit_of_sample = match(z, values), n_units = M,
       positions = m + 1L, log_odds = full, bounds = bounds, prior = spec$threshold_prior,
       lambda_count = lambda_count, prior_replicate = prior_replicate,
       max_thresholds = spec$max_thresholds, min_group_size = spec$min_group_size, unit_n = unit_n)
}

# Threshold values (observed values at which the groups are cut) for threshold positions.
ThresholdValues <- function(positions, values) values[positions - 1L]

LogThresholdPrior <- function(positions, sg) {
  if (length(positions) > sg$max_thresholds) return(-Inf)
  if (!is.null(sg$unit_n) && sg$min_group_size > 1) {
    sizes <- diff(c(0, cumsum(sg$unit_n)[positions - 1L], sum(sg$unit_n)))
    if (any(sizes < sg$min_group_size)) return(-Inf)
  }
  replicate <- if (is.null(sg$prior_replicate)) 1L else sg$prior_replicate
  lp <- sum(sg$log_odds[positions])
  if (identical(sg$prior, "geometric")) lp <- replicate * lp
  if (identical(sg$prior, "exponential+poisson")) lp <- lp + replicate * LogPoissonMass(length(positions), sg$lambda_count)
  lp
}
