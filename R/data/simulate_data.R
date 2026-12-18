# Simulation of data from a DBN model (see dbn_models.R).
#
# SimulateData(model, N, T) returns list(data, truth): `data` is a long data.frame (Sample_Id, Time = 0..T,
# X_1, ...) and `truth` is the generating model, extended with `allocation` (group of every sample) for GH-DBNs.
# For GH-DBNs the N samples are split into non-empty groups with Dirichlet-multinomial sizes
# `dirichlet_alpha` controls the variability of the group sizes. Alternatively `allocation`
# (integer vector of length N with values 1..n_groups, e.g. from SimulateStaticGrouping) fixes the groups.
SimulateData <- function(model, N, T, dirichlet_alpha = 10, allocation = NULL) {
  k <- length(model$variables)
  truth <- model
  if (model$type == "NH") {
    if (any(unlist(model$changepoints) > T)) stop("The model has changepoints beyond T = ", T, ".")
    per_outcome <- is.list(model$changepoints)
    seg_time <- if (per_outcome) lapply(model$changepoints, SegmentIndexFromChangepoints, n_time = T) else
      SegmentIndexFromChangepoints(model$changepoints, T)
    segment_of <- function(s, t, i) rep(if (per_outcome) seg_time[[i]][t] else seg_time[t], length(s))
  } else if (model$type == "GH") {
    G <- model$n_groups
    if (!is.null(allocation)) {
      if (length(allocation) != N || any(!allocation %in% seq_len(G))) stop("`allocation` must have length N and values in 1..n_groups.")
      v <- as.integer(allocation)
    } else {
      if (N < G) stop("N must be at least the number of groups.")
      w <- rgamma(G, dirichlet_alpha); w <- w / sum(w)
      v <- sample(rep(seq_len(G), 1L + as.integer(rmultinom(1, N - G, w))))
    }
    truth$allocation <- v
    segment_of <- function(s, t, i) v[s]
  } else {
    segment_of <- function(s, t, i) rep(1L, length(s))
  }

  D <- array(NA_real_, dim = c(N, T + 1L, k), dimnames = list(NULL, NULL, model$variables))
  D[, 1, ] <- rnorm(N * k, 0, sqrt(model$noise_var))
  for (t in seq_len(T)) {
    Z <- cbind(1, matrix(D[, t, ], N, k))   # matrix() keeps the shape for a single time series (N = 1)
    for (i in seq_len(k)) {
      h <- segment_of(seq_len(N), t, i)
      D[, t + 1L, i] <- rowSums(model$coefficients[[i]][h, , drop = FALSE] * Z) + rnorm(N, 0, sqrt(model$noise_var))
    }
  }
  list(data = DataArrayToLong(D, samples = seq_len(N), times = 0:T), truth = truth)
}

# Static variable that determines the group of each sample (for LUME_GH_static); pass $allocation to
# SimulateData(model, N, T, allocation = ) so that data and static variable agree.
#   type "continuous": values uniform on `range` rounded to `digits`; groups are the intervals cut by `thresholds`
#                      (default: n_groups - 1 equally spaced values), (-Inf, t1], (t1, t2], ...
#   type "discrete":   a factor with `n_levels` levels sampled uniformly; the levels are assigned to the groups
#                      (every group gets at least one level, so n_levels >= n_groups).
# Returns list(static (data.frame with sample_id and the variable), allocation, thresholds).
# Discretise a numeric vector into an ordinal variable with `length(labels)` levels, using the quantiles
# of `x` as cut points (so the levels are roughly balanced) - for building examples / test data for the
# ordinal-variable extension out of a simulated continuous variable. `labels` gives the
# levels from smallest to largest (also the value to pass as the corresponding entry of `ordinal = list(...)`).
DiscretizeOrdinal <- function(x, labels = c("low", "medium", "high")) {
  breaks <- quantile(x, probs = seq(0, 1, length.out = length(labels) + 1), na.rm = TRUE, type = 1)
  breaks[1] <- -Inf; breaks[length(breaks)] <- Inf
  as.character(cut(x, breaks = unique(breaks), labels = labels[seq_len(length(unique(breaks)) - 1)], right = TRUE))
}

SimulateStaticGrouping <- function(N, type = c("continuous", "discrete"), n_groups = 3, range = c(24, 32), digits = 1,
                                   thresholds = NULL, n_levels = 6, sample_id = "Sample_Id", name = "static") {
  type <- match.arg(type)
  if (type == "continuous") {
    if (is.null(thresholds)) thresholds <- seq(range[1], range[2], length.out = n_groups + 1)[2:n_groups]
    repeat {
      z <- round(runif(N, range[1], range[2]), digits)
      allocation <- 1L + findInterval(z, thresholds, left.open = TRUE)
      if (length(unique(allocation)) == n_groups) break
    }
    static <- data.frame(id = seq_len(N), z); names(static) <- c(sample_id, name)
    return(list(static = static, allocation = allocation, thresholds = thresholds))
  }
  if (n_levels < n_groups) stop("n_levels must be at least n_groups.")
  level_group <- sample(rep(seq_len(n_groups), length.out = n_levels))
  repeat {
    lev <- sample.int(n_levels, N, replace = TRUE)
    allocation <- level_group[lev]
    if (length(unique(allocation)) == n_groups) break
  }
  static <- data.frame(id = seq_len(N), factor(paste0("L", lev), levels = paste0("L", seq_len(n_levels)))); names(static) <- c(sample_id, name)
  list(static = static, allocation = as.integer(allocation), thresholds = NULL)
}
