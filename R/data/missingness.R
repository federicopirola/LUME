# Missing-at-random (MAR) missingness for simulated data, driven by the parents of each variable
# (ApplyMCARMissingness(), the completely-at-random counterpart, is in data_preparation.R).
#
# Mechanism (Gaussian copula / probit selection model). For every cell (sample, time t, child i):
#   score  q = standardised linear combination of the parents of i at t - 1                 (q ~ N(0, 1))
#   latent z = strength * q + sqrt(1 - strength^2) * e,   e ~ N(0, 1)                      (z ~ N(0, 1))
#   the cell is missing iff z > qnorm(1 - rate)
# so (q, z) are jointly Gaussian with correlation `strength`, P(missing) = rate marginally, and
#   P(missing | q) = pnorm((strength * q - qnorm(1 - rate)) / sqrt(1 - strength^2)).
# strength = 0 is MCAR; strength -> 1 approaches a deterministic threshold on q; a negative value makes LOW
# scores go missing.
#
# Why the data are MAR and not MNAR. A parent may itself be missing. Using its true value then would make the
# mechanism depend on unobserved data (MNAR). With driver_values = "observed" the value used for parent j is
# the one at t - 1 if observed, otherwise the last value of j observed before (0 = its mean, if none yet). The
# mask is built forward in time, so the probability of the whole missingness pattern is a function of the
# OBSERVED values only: Rubin's MAR. driver_values = "true" uses the true parent values (MNAR, for a
# sensitivity analysis).
#
# Standardisation. The data are linear-Gaussian, so the mean and covariance of X^t follow exactly from the
# generating model (DBNMoments); no quantity of the simulated dataset itself is used.

# Exact marginal mean (k x (T+1)) and covariance (k x k x (T+1)) of the process of SimulateData(), for the
# coefficient row `row_of_t[t]` used for the transition into time t (segment for NH, group for GH).
DBNMoments <- function(model, T, row_of_t) {
  k <- length(model$variables)
  m <- matrix(0, k, T + 1L)
  V <- array(0, c(k, k, T + 1L))
  V[, , 1] <- diag(model$noise_var, k)
  for (t in seq_len(T)) {
    B <- do.call(rbind, lapply(model$coefficients, function(co) co[row_of_t[t], ]))   # k x (k + 1)
    A <- B[, -1, drop = FALSE]
    m[, t + 1L] <- B[, 1] + A %*% m[, t]
    V[, , t + 1L] <- A %*% V[, , t] %*% t(A) + diag(model$noise_var, k)
  }
  list(mean = m, cov = V)
}

# Regime (group for GH, 1 otherwise) of every sample, the coefficient row used for the transition into time t, and
# the exact moments of every regime.
.RegimeMoments <- function(truth, T, samples) {
  N <- length(samples)
  if (truth$type == "NH" && is.list(truth$changepoints)) {
    stop("Parent-driven missingness does not support changepoints that differ across regressions yet.")
  }
  if (truth$type == "GH") {
    regime <- truth$allocation[as.integer(samples)]
    if (anyNA(regime)) stop("Sample ids must be those of SimulateData() for a GH model.")
    row_of <- function(g, t) g
  } else {
    regime <- rep(1L, N)
    seg <- if (truth$type == "NH") SegmentIndexFromChangepoints(truth$changepoints, T) else rep(1L, T)
    row_of <- function(g, t) seg[t]
  }
  moments <- lapply(seq_len(max(regime)), function(g)
    DBNMoments(truth, T, vapply(seq_len(T), function(t) row_of(g, t), numeric(1))))
  list(regime = regime, row_of = row_of, moments = moments)
}

# data, truth   $data and $truth of SimulateData() (DBN, NH or GH model); `data` must be complete.
# rate          marginal probability that a cell is missing (as in ApplyMCARMissingness).
# strength      copula correlation between the parents' score and the missingness latent, in (-1, 1).
# drivers       weights of the parents in the score: "coefficients" (default) the true coefficients, so the score
#               is the standardised expected value of the child given its parents - cells expected to be high are
#               the ones that go missing; "random" equal weights with a random sign per edge (missingness depends
#               on the parents, but not through the regression that generates the child).
# driver_values "observed" (MAR, default) or "true" (MNAR), see above.
# variables     variables that can go missing (default all); the others stay complete.
# Cells at t = 0 and variables without parents have no driver and are missing completely at random.
#
# Returns `data` with NAs, with attribute "missingness": list(rate, strength, drivers, driver_values,
# realised_rate, driven_share (share of eligible cells that had a driver), probability (data.frame shaped like
# `data` with the missing probability of every cell)).
ApplyMARMissingness <- function(data, rate, truth, strength = 0.7, drivers = c("coefficients", "random"),
                                driver_values = c("observed", "true"), variables = truth$variables,
                                sample_id = "Sample_Id", time_id = "Time") {
  drivers <- match.arg(drivers)
  driver_values <- match.arg(driver_values)
  if (!inherits(truth, "lume_dbn_model")) stop("`truth` must be the generating model, e.g. SimulateData(...)$truth.")
  if (!(rate >= 0 && rate < 1)) stop("`rate` must lie in [0, 1).")
  if (!(abs(strength) < 1)) stop("`strength` must lie in (-1, 1).")
  unknown <- setdiff(variables, truth$variables)
  if (length(unknown)) stop("Unknown variable(s): ", paste(unknown, collapse = ", "))
  arr <- LongToDataArray(data, sample_id, time_id, truth$variables)
  X <- arr$D
  if (anyNA(X)) stop("`data` must be complete: missingness is applied to fully simulated data.")
  N <- dim(X)[1]; T <- dim(X)[2] - 1L; k <- length(truth$variables)
  parents <- lapply(seq_len(k), function(i) unname(which(truth$adjacency[i, ] == 1L)))
  eligible <- truth$variables %in% variables

  rm <- .RegimeMoments(truth, T, arr$samples)
  regime <- rm$regime; row_of <- rm$row_of; moments <- rm$moments
  signs <- matrix(sample(c(-1, 1), k * k, replace = TRUE), k, k)   # used by drivers = "random"

  cut <- qnorm(1 - rate)
  miss <- array(FALSE, dim(X)); prob <- array(0, dim(X)); driven <- array(FALSE, dim(X))
  U <- matrix(0, N, k)   # standardised value of every variable that currently drives its children
  for (t in 0:T) {
    for (i in which(eligible)) {
      q <- rep(NA_real_, N)
      pa <- parents[[i]]
      if (t >= 1L && length(pa) > 0) {
        for (g in unique(regime)) {
          who <- which(regime == g)
          Vp <- matrix(moments[[g]]$cov[pa, pa, t], length(pa))          # covariance of the parents at t - 1
          sd_p <- sqrt(diag(Vp))
          w <- if (drivers == "coefficients") truth$coefficients[[i]][row_of(g, t), pa + 1L] * sd_p else signs[i, pa]
          norm <- sqrt(drop(t(w) %*% (Vp / outer(sd_p, sd_p)) %*% w))
          if (norm > 1e-8) q[who] <- drop(U[who, pa, drop = FALSE] %*% w) / norm
        }
      }
      has <- !is.na(q)
      shift <- ifelse(has, strength * q, 0)
      scale <- ifelse(has, sqrt(1 - strength^2), 1)
      miss[, t + 1L, i] <- shift + scale * rnorm(N) > cut
      prob[, t + 1L, i] <- pnorm((shift - cut) / scale)
      driven[, t + 1L, i] <- has
    }
    # Values at t become the drivers of t + 1; a missing one keeps the last observed value (MAR).
    for (g in unique(regime)) {
      who <- which(regime == g)
      for (j in seq_len(k)) {
        u <- (X[who, t + 1L, j] - moments[[g]]$mean[j, t + 1L]) / sqrt(moments[[g]]$cov[j, j, t + 1L])
        seen <- if (driver_values == "true") rep(TRUE, length(who)) else !miss[who, t + 1L, j]
        U[who[seen], j] <- u[seen]
      }
    }
  }

  # Write the NAs / probabilities back in the row order of `data`.
  pos <- cbind(match(data[[sample_id]], arr$samples), match(data[[time_id]], arr$times))
  probability <- data[c(sample_id, time_id)]
  for (i in seq_len(k)) {
    v <- truth$variables[i]
    data[[v]][miss[cbind(pos, i)]] <- NA
    probability[[v]] <- prob[cbind(pos, i)]
  }
  attr(data, "missingness") <- list(rate = rate, strength = strength, drivers = drivers, driver_values = driver_values,
    realised_rate = mean(miss[, , eligible]), driven_share = mean(driven[, , eligible]), probability = probability)
  data
}

# Missingness driven by always-observed ROOT nodes (nodes without parents in the generating network), for networks
# from RandomDBNStructure(n_roots = ). Roots are never missing; the other variables (or `variables`) go missing with
#   z = strength * q + sqrt(1 - strength^2) * e  >  qnorm(1 - rate_within),
# as in ApplyMARMissingness(), but q is built from the roots at t - 1 only. The drivers are always observed, so the
# pattern depends on observed data only (MAR) whatever the missingness of the other variables, with no need to
# substitute missing parents.
# rate         share of missing entries: of ALL entries (rate_scope = "overall", default, as in ApplyMCARMissingness)
#              or of the entries of the incomplete variables ("incomplete"). With "overall" the rate inside the
#              incomplete variables is rate * k / (number of incomplete variables), which must stay below 1.
# Each variable is driven by its own root parents (true edges), so the mechanism is informative about the value of
# the variable. A variable with a root among its parents always has a driver, as RandomDBNStructure(n_roots = )
# guarantees; cells at t = 0 are missing completely at random.
# weights      "equal" (default): every driver has weight 1, so the mechanism does not reuse the regression
#              coefficients (the mechanism parameters are then distinct from the model parameters, as ignorability
#              requires); "coefficients": the true coefficients (standardised expected value of the child).
# Returns `data` with NAs and attribute "missingness" (rates, incomplete variables, driver roots of every variable,
# probability of every cell).
ApplyRootMARMissingness <- function(data, rate, truth, strength = 0.7,
                                    weights = c("equal", "coefficients"), rate_scope = c("overall", "incomplete"),
                                    variables = NULL, sample_id = "Sample_Id", time_id = "Time") {
  weights <- match.arg(weights); rate_scope <- match.arg(rate_scope)
  if (!inherits(truth, "lume_dbn_model")) stop("`truth` must be the generating model, e.g. SimulateData(...)$truth.")
  if (!(abs(strength) < 1)) stop("`strength` must lie in (-1, 1).")
  arr <- LongToDataArray(data, sample_id, time_id, truth$variables)
  X <- arr$D
  if (anyNA(X)) stop("`data` must be complete: missingness is applied to fully simulated data.")
  N <- dim(X)[1]; T <- dim(X)[2] - 1L; k <- length(truth$variables)
  parents <- lapply(seq_len(k), function(i) unname(which(truth$adjacency[i, ] == 1L)))
  roots <- which(lengths(parents) == 0)
  if (length(roots) == 0) stop("The network has no root node; generate it with RandomDBNStructure(n_roots = ).")
  incomplete <- if (is.null(variables)) setdiff(seq_len(k), roots) else match(variables, truth$variables)
  if (anyNA(incomplete)) stop("Unknown variable(s) in `variables`.")
  if (any(incomplete %in% roots)) stop("Root nodes drive the missingness and must stay observed: ",
                                       paste(truth$variables[intersect(incomplete, roots)], collapse = ", "))
  rate_within <- if (rate_scope == "overall") rate * k / length(incomplete) else rate
  if (!(rate_within >= 0 && rate_within < 1)) {
    stop("A rate of ", rate, " (", rate_scope, ") needs ", round(rate_within, 2), " inside the ", length(incomplete),
         " incomplete variables; at most ", round((length(incomplete) / k), 2), " of all entries can be missing.")
  }

  rm <- .RegimeMoments(truth, T, arr$samples)
  regime <- rm$regime; row_of <- rm$row_of; moments <- rm$moments
  driver_of <- lapply(seq_len(k), function(i) intersect(parents[[i]], roots))

  cut <- qnorm(1 - rate_within)
  miss <- array(FALSE, dim(X)); prob <- array(0, dim(X)); driven <- array(FALSE, dim(X))
  for (t in 0:T) {
    for (i in incomplete) {
      q <- rep(NA_real_, N)
      dr <- driver_of[[i]]
      if (t >= 1L && length(dr) > 0) {
        for (g in unique(regime)) {
          who <- which(regime == g)
          Vd <- matrix(moments[[g]]$cov[dr, dr, t], length(dr))          # covariance of the drivers at t - 1
          sd_d <- sqrt(diag(Vd))
          u <- (X[who, t, dr, drop = FALSE] - rep(moments[[g]]$mean[dr, t], each = length(who))) /
            rep(sd_d, each = length(who))
          w <- if (weights == "equal") rep(1, length(dr)) else truth$coefficients[[i]][row_of(g, t), dr + 1L] * sd_d
          norm <- sqrt(drop(t(w) %*% (Vd / outer(sd_d, sd_d)) %*% w))
          if (norm > 1e-8) q[who] <- drop(matrix(u, length(who)) %*% w) / norm
        }
      }
      has <- !is.na(q)
      shift <- ifelse(has, strength * q, 0)
      scale <- ifelse(has, sqrt(1 - strength^2), 1)
      miss[, t + 1L, i] <- shift + scale * rnorm(N) > cut
      prob[, t + 1L, i] <- pnorm((shift - cut) / scale)
      driven[, t + 1L, i] <- has
    }
  }

  pos <- cbind(match(data[[sample_id]], arr$samples), match(data[[time_id]], arr$times))
  probability <- data[c(sample_id, time_id)]
  for (i in seq_len(k)) {
    v <- truth$variables[i]
    data[[v]][miss[cbind(pos, i)]] <- NA
    probability[[v]] <- prob[cbind(pos, i)]
  }
  attr(data, "missingness") <- list(rate = rate, rate_scope = rate_scope, rate_within = rate_within, strength = strength,
    weights = weights, roots = truth$variables[roots], incomplete = truth$variables[incomplete],
    driver_of = setNames(lapply(driver_of, function(d) truth$variables[d]), truth$variables),
    realised_rate = mean(miss), realised_rate_within = mean(miss[, , incomplete]),
    driven_share = mean(driven[, , incomplete]), probability = probability)
  data
}
