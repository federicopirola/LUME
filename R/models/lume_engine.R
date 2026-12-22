# Shared MCMC engine behind LUME_DBN, LUME_NH, LUME_GH and LUME_GH_static.
#
# One MCMC iteration updates, for every outcome i in turn,
#   1. the parent set (and the global mean vector when coefficients are coupled)  - MH on the marginal likelihood
#   2. the changepoint set (NH only)                                             - MH on the marginal likelihood
#   2b. the global mean vector again, given the resulting (possibly unchanged) structure - Gibbs, opt-out via
#       ctx$resample_mu_every_iteration; see LUME_NH/LUME_GH for why this is on by default
#   3. sigma2, beta_h, delta2 (UpdateParameters)                                  - Gibbs
# After every `imputation_period` iterations the missing values are updated by Gibbs sampling, the latent
# representation of any ordinal variable is resampled and re-standardised, and (GH only)
# the grouping is updated `imputation_period` times: collapsed Gibbs sampling of the allocation vector
# (latent groups, or profiles of discrete static variables) or MH on the threshold set (continuous static
# variable). After every grouping update the global mean vectors are resampled.
#
# The state of each outcome is a list(parents, mu, beta, sigma2, delta2, changepoints):
#   parents      variable indices of the parents (intercept implicit)
#   mu, beta     full covariate space (intercept + k variables); zero for excluded covariates
#   beta         one row per segment (NH) / group (GH) / a single row (DBN)
# Data enter the samplers only through the sufficient statistics of the current completed data.
# GH units: samples (latent groups), profiles (discrete static variables) or distinct values of the static
# variable (continuous); `unit_of_sample` maps every sample to its unit.
#
# `restricted_times`: named list, e.g. list(BPD = 13) - variables whose OWN
# parent-set/parameter updates (and, for GH, own contribution to the shared group/threshold decision) should
# be learned only from the transition(s) ending at the given time value(s), not the full time series. Their
# latent entries elsewhere are still imputed normally (ImputeMissingValues/ResampleOrdinalLatents), so
# self-loop/parent information still flows into the latent path - it just never feeds back into learning. For
# an outcome observed only at (say) the last time point of a long series, this avoids the ~1 real : many
# synthetic imbalance that otherwise dilutes its coefficients and structure towards the prior.
# NH: a restricted variable's changepoint search is skipped entirely (there is
# only one real transition, nothing to locate a changepoint from), so it keeps a single segment for the whole
# run. See UnitSufficientStatsRestricted() (R/stats/sufficient_statistics.R) for the statistics themselves.
RestrictedTimesSetup <- function(restricted_times, variables, arr_times) {
  if (is.null(restricted_times)) return(list(idx = integer(0), predictor_pos = list()))
  if (is.null(names(restricted_times)) || any(names(restricted_times) == "") || anyDuplicated(names(restricted_times))) {
    stop("`restricted_times` must be a named list with one distinct entry per restricted variable.")
  }
  bad_var <- setdiff(names(restricted_times), variables)
  if (length(bad_var)) stop("`restricted_times` names variable(s) not in the data: ", paste(bad_var, collapse = ", "))
  idx <- match(names(restricted_times), variables)
  predictor_pos <- lapply(restricted_times, function(tv) {
    resp_pos <- match(tv, arr_times)
    if (anyNA(resp_pos)) stop("`restricted_times` gives time value(s) not present in the data: ", paste(tv[is.na(resp_pos)], collapse = ", "))
    if (any(resp_pos < 2)) stop("`restricted_times` cannot include the first time point (no preceding transition to learn from).")
    resp_pos - 1L
  })
  list(idx = idx, predictor_pos = predictor_pos)
}

# Length-k list (NULL for unrestricted outcomes) of UnitSufficientStatsRestricted() objects, rebuilt whenever D
# changes. `unit`/`unit_of_sample` mirror UnitSufficientStats()'s own modes (GH: "subject"; DBN/NH: "time").
BuildRestrictedUS <- function(D, unit, unit_of_sample, k, restricted_idx, restricted_predictor_pos) {
  out <- vector("list", k)
  for (j in seq_along(restricted_idx)) {
    i <- restricted_idx[j]
    out[[i]] <- UnitSufficientStatsRestricted(D, unit, unit_of_sample, restricted_predictor_pos[[j]])
  }
  out
}
# AggregateStats() analogue of `restricted_us`, rebuilt whenever the partition changes (GH: the shared
# allocation `v`) or whenever `restricted_us` itself changes (D changed). `partition` is either a vector shared
# by every restricted outcome (GH: same units for all) or a function(usr) returning one - DBN/NH always use a
# single segment (no changepoints for a restricted variable, see RunLUME), sized to that variable's own number
# of restricted transitions.
BuildRestrictedAgg <- function(restricted_us, restricted_idx, partition) {
  out <- vector("list", length(restricted_us))
  for (i in restricted_idx) {
    part <- if (is.function(partition)) partition(restricted_us[[i]]) else partition
    out[[i]] <- AggregateStats(restricted_us[[i]], part)
  }
  out
}

# `alpha_delta`/`beta_delta` (delta2's Inverse-Gamma prior) accept a single value, applied to every outcome, or
# a vector of length k (number of fitted variables), one value per outcome in data-column order - validated in
# each public model function before RunLUME is called (they know k without parsing the data array).
ValidateDeltaPrior <- function(val, name, k) {
  if (!(is.numeric(val) && length(val) %in% c(1L, k) && all(is.finite(val)) && all(val > 0))) {
    stop("`", name, "` must be a single positive number, or a positive numeric vector of length ", k,
        " (one per fitted variable, in the same order as the data columns).")
  }
}

# Expands `alpha_delta`/`beta_delta` (as validated by ValidateDeltaPrior: length 1 or k) into length-k vectors,
# one entry per outcome, for direct indexing in UpdateParameters(). A length-k input is used exactly as given,
# for every outcome (the caller has taken explicit control, including of any restricted outcome). A scalar
# input applies to every UNRESTRICTED outcome unchanged; for a `restricted_times` outcome, `beta_delta` is
# additionally scaled by `1 / frac`, `frac` = (number of its restricted time points) / n_time = how much of the
# full time series it actually contributes to its own sufficient statistics (see
# R/stats/sufficient_statistics.R's UnitSufficientStatsRestricted()). Reparameterising IG(alpha, beta) as
# Scaled-Inv-chi2(nu0 = 2*alpha, s0^2 = beta/alpha) makes the intent precise: s0^2 is the prior's typical/target
# delta2 value, nu0 its pseudo-sample-size (confidence). Scaling `beta_delta` alone by 1/frac raises s0^2 by
# 1/frac while leaving nu0 (hence alpha_delta) untouched - i.e. it keeps the SAME prior confidence as a
# fully-observed outcome but raises the prior's target scale in proportion to how much less real evidence this
# outcome actually has, so the H*m/2-dominated posterior shape isn't left fighting a prior still
# calibrated for full-series evidence. See README.md for the derivation.
ResolveDeltaPrior <- function(alpha_delta, beta_delta, k, restricted_idx, restricted_predictor_pos, n_time) {
  auto_alpha <- length(alpha_delta) == 1L; auto_beta <- length(beta_delta) == 1L
  alpha_v <- if (auto_alpha) rep(as.numeric(alpha_delta), k) else as.numeric(alpha_delta)
  beta_v <- if (auto_beta) rep(as.numeric(beta_delta), k) else as.numeric(beta_delta)
  for (j in seq_along(restricted_idx)) {
    i <- restricted_idx[j]
    frac <- length(restricted_predictor_pos[[j]]) / n_time
    if (auto_beta) beta_v[i] <- beta_v[i] / frac
  }
  list(alpha_delta = alpha_v, beta_delta = beta_v)
}

# `fixed_structure` (LUME_GH_static only): NULL (default), or a k x k 0/1 matrix in the same convention as
# edge_scores (rows = children, columns = parents) specifying every outcome's parent set exactly, so the
# parent-set MH step (UpdateParentSet) is skipped entirely, for every outcome, for the whole run. Returns a
# length-k list of integer parent-index vectors (NULL for every outcome when fixed_structure is NULL, matching
# the restricted_idx-style convention: downstream code only ever needs a single is.null() check). Shape/0-1/
# self-loop validation only - the deeper mandatory/forbidden consistency check needs ctx$edge_status, which
# only exists once PrepareStructurePrior has run; see CheckFixedStructure() below.
FixedStructureSetup <- function(fixed_structure, variables, self_loop) {
  k <- length(variables)
  if (is.null(fixed_structure)) return(vector("list", k))
  if (!is.matrix(fixed_structure) || any(dim(fixed_structure) != k))
    stop("`fixed_structure` must be a ", k, " x ", k, " matrix (rows = children, columns = parents).")
  M <- fixed_structure
  if (!is.null(rownames(M)) || !is.null(colnames(M))) {
    if (!all(variables %in% rownames(M)) || !all(variables %in% colnames(M)))
      stop("Row and column names of `fixed_structure` must contain all variable names: ", paste(variables, collapse = ", "))
    M <- M[variables, variables]
  }
  Mn <- suppressWarnings(matrix(as.numeric(M), k, k))
  if (anyNA(Mn) || !all(Mn %in% c(0, 1))) stop("`fixed_structure` must contain only 0/1 (or logical) values.")
  if (!self_loop && any(diag(Mn) != 0))
    stop("`fixed_structure` has a self-loop but `self_loop = FALSE`; set self_loop = TRUE or remove the diagonal entries.")
  lapply(seq_len(k), function(i) which(Mn[i, ] == 1))
}

# Validates a non-NULL fixed_structure[[i]] against the expert structural prior's mandatory/forbidden edges
# (ctx$edge_status, from PrepareStructurePrior): every mandatory edge must be present, every forbidden edge must
# be absent. No-op when fixed_structure wasn't given, or when the structure prior doesn't use expert scores (no
# mandatory/forbidden edges to be consistent with).
CheckFixedStructure <- function(fixed_parents, ctx, variables) {
  if (!UsesExpertScores(ctx)) return(invisible(NULL))
  for (i in seq_along(fixed_parents)) {
    given <- fixed_parents[[i]]
    if (is.null(given)) next
    status <- ctx$edge_status[[i]]
    missing_fixed <- setdiff(status$fixed, given)
    extra_forbidden <- intersect(status$forbidden, given)
    if (length(missing_fixed) || length(extra_forbidden)) {
      stop("`fixed_structure` for outcome '", variables[i], "' is inconsistent with the expert structural prior: ",
          if (length(missing_fixed)) paste0("missing mandatory parent(s) ", paste(variables[missing_fixed], collapse = ", "), ". ") else "",
          if (length(extra_forbidden)) paste0("includes forbidden parent(s) ", paste(variables[extra_forbidden], collapse = ", "), ".") else "")
    }
  }
  invisible(NULL)
}

# `fixed_thresholds` (LUME_GH_static, continuous grouping only): NULL (default), or a numeric vector of
# threshold VALUES on the static variable's own scale (not candidate positions), so the threshold-set MH step
# (UpdateThresholds) is skipped entirely, for the whole run. Returns NULL, or the validated integer candidate-
# position vector (sg's own indexing: position p means a threshold at sg$values[p - 1], see
# R/stats/static_grouping.R) ready to use directly as `thr`.
FixedThresholdsSetup <- function(fixed_thresholds, sg, continuous) {
  if (is.null(fixed_thresholds)) return(NULL)
  if (!continuous) stop("`fixed_thresholds` is only valid with static_type = \"continuous\".")
  if (length(fixed_thresholds) > sg$max_thresholds)
    stop("`fixed_thresholds` has more thresholds than max_thresholds = ", sg$max_thresholds, ".")
  pos <- match(fixed_thresholds, sg$values) + 1L
  bad_val <- fixed_thresholds[is.na(pos)]
  if (length(bad_val)) stop("`fixed_thresholds` value(s) not among the observed static values: ", paste(bad_val, collapse = ", "))
  infeasible <- setdiff(pos, sg$positions)
  if (length(infeasible)) stop("`fixed_thresholds` value(s) violate min_group_size or the threshold bounds: ",
                               paste(ThresholdValues(infeasible, sg$values), collapse = ", "))
  sort(pos)
}

# Plausible clinical ranges of continuous variables. `variable_bounds`: named list, one c(lower, upper) per
# bounded variable on its ORIGINAL scale (NA or +-Inf = open on that side), e.g. list(FiO2 = c(0.21, 1)).
# Returns a k x 2 matrix (columns lower, upper; -Inf/Inf = unbounded) or NULL when no bound is given.
VariableBoundsSetup <- function(variable_bounds, variables, ordinal_index) {
  if (is.null(variable_bounds)) return(NULL)
  nm <- names(variable_bounds)
  if (!is.list(variable_bounds) || is.null(nm) || any(nm == "") || anyDuplicated(nm)) {
    stop("`variable_bounds` must be a named list with one c(lower, upper) entry per bounded variable.")
  }
  unknown <- setdiff(nm, variables)
  if (length(unknown)) stop("`variable_bounds` names unknown variable(s): ", paste(unknown, collapse = ", "))
  ordinal_named <- intersect(nm, variables[ordinal_index])
  if (length(ordinal_named)) stop("`variable_bounds` applies to continuous variables; ordinal variable(s) ",
                                  paste(ordinal_named, collapse = ", "), " are constrained by their levels.")
  out <- cbind(lower = rep(-Inf, length(variables)), upper = rep(Inf, length(variables)))
  rownames(out) <- variables
  for (v in nm) {
    b <- suppressWarnings(as.numeric(variable_bounds[[v]]))
    if (length(b) != 2) stop("`variable_bounds$", v, "` must be c(lower, upper).")
    b[is.na(b)] <- c(-Inf, Inf)[is.na(b)]
    if (!(b[1] < b[2])) stop("`variable_bounds$", v, "`: lower must be smaller than upper.")
    out[v, ] <- b
  }
  out
}

# Warns about observed values outside the plausible range (they are kept as given; only imputed values are constrained).
CheckObservedWithinBounds <- function(D, bounds, variables) {
  for (i in which(is.finite(bounds[, 1]) | is.finite(bounds[, 2]))) {
    x <- D[, , i]
    n_out <- sum(!is.na(x) & (x < bounds[i, 1] | x > bounds[i, 2]))
    if (n_out > 0) warning(n_out, " observed value(s) of '", variables[i], "' lie outside its plausible range [",
                           bounds[i, 1], ", ", bounds[i, 2], "]; they are kept, only imputed values are constrained.",
                           call. = FALSE)
  }
}

# Bounds on the original scale -> scale of the standardised data (`mean`/`sd` as in fit$standardization; NA = not standardised).
StandardizeBounds <- function(bounds, mean, sd) {
  for (i in seq_len(nrow(bounds))) {
    if (!is.na(mean[i])) bounds[i, ] <- (bounds[i, ] - mean[i]) / sd[i]
  }
  bounds
}

# Moves imputed entries (`miss`) into their variable's bounds (the mean-based initial imputation need not respect them).
ClipImputed <- function(D, miss, bounds) {
  for (i in seq_len(dim(D)[3])) {
    if (!is.finite(bounds[i, 1]) && !is.finite(bounds[i, 2])) next
    m <- matrix(miss[, , i], dim(D)[1], dim(D)[2])
    x <- matrix(D[, , i], dim(D)[1], dim(D)[2])
    x[m] <- pmin(pmax(x[m], bounds[i, 1]), bounds[i, 2])
    D[, , i] <- x
  }
  D
}

# Wall-clock seconds of one run: the four timed blocks of the sampler (accumulated over all iterations) and
# `other` = everything else (set-up, sufficient-statistics refresh, storage, post-processing).
Timing <- function(blocks, total) c(total = total, blocks, other = total - sum(blocks))

RunLUME <- function(model, data, sample_id, time_id, epochs, imputation_period, ctx,
                    standardize, init_min_obs, init_allocation = "separate", verbose_every, static = NULL,
                    ordinal = NULL, restricted_times = NULL, fixed_structure = NULL, fixed_thresholds = NULL,
                    variable_bounds = NULL) {
  run_start <- proc.time()[[3L]]
  if (!is.null(ordinal)) data <- PrepareOrdinalColumns(ordinal, data)
  arr <- LongToDataArray(data, sample_id, time_id)
  variables <- arr$variables
  D <- arr$D
  ord <- InitializeOrdinalLatents(D, ordinal, arr$variables)
  D <- ord$D
  ordinal_index <- if (is.null(ord$info)) integer(0) else vapply(ord$info, `[[`, integer(1), "index")
  bounds <- VariableBoundsSetup(variable_bounds, arr$variables, ordinal_index)
  if (!is.null(bounds)) CheckObservedWithinBounds(D, bounds, arr$variables)
  if (standardize) {
    std <- StandardizeDataArray(D, exclude = ordinal_index)
    D <- std$D; std_mean <- std$mean; std_sd <- std$sd
  } else {
    std_mean <- rep(NA_real_, dim(D)[3]); std_sd <- rep(NA_real_, dim(D)[3])
  }
  bounds_std <- if (is.null(bounds)) NULL else StandardizeBounds(bounds, std_mean, std_sd)
  k <- length(variables); N <- dim(D)[1]; n_time <- dim(D)[2] - 1L; p <- k + 1L
  ctx <- c(ctx, list(k = k, p = p, n_time = n_time))
  ctx <- PrepareStructurePrior(ctx, variables)
  fixed_parents <- FixedStructureSetup(fixed_structure, variables, ctx$self_loop)
  CheckFixedStructure(fixed_parents, ctx, variables)
  if (model == "NH" && n_time < 2) stop("NH-DBNs need at least two transitions (T >= 2).")
  if (is.null(ctx$rho)) ctx$rho <- if (n_time > 1) 1 / (n_time - 1) else 0.5
  n_blocks <- epochs %/% imputation_period
  if (n_blocks < 1) stop("`epochs` must be at least `imputation_period`.")
  if (epochs %% imputation_period != 0) {
    warning("`epochs` is not a multiple of `imputation_period`; running ", n_blocks * imputation_period, " epochs.")
  }
  epochs <- n_blocks * imputation_period

  rt <- RestrictedTimesSetup(restricted_times, variables, arr$times)
  restricted_idx <- rt$idx; restricted_predictor_pos <- rt$predictor_pos

  dp <- ResolveDeltaPrior(ctx$alpha_delta, ctx$beta_delta, k, restricted_idx, restricted_predictor_pos, n_time)
  ctx$alpha_delta <- dp$alpha_delta; ctx$beta_delta <- dp$beta_delta

  sg <- if (is.null(static)) NULL else PrepareStaticGrouping(static, arr$samples)
  continuous <- !is.null(sg) && sg$kind == "continuous"
  fixed_thr_positions <- FixedThresholdsSetup(fixed_thresholds, sg, continuous)
  unit_of_sample <- if (is.null(sg)) seq_len(N) else sg$unit_of_sample
  n_units <- max(unit_of_sample)

  miss <- is.na(D)
  miss_index <- which(miss, arr.ind = TRUE)
  any_missing <- nrow(miss_index) > 0
  if (length(restricted_idx) > 0) {
    for (j in seq_along(restricted_idx)) {
      i <- restricted_idx[j]; resp_pos <- restricted_predictor_pos[[j]] + 1L
      if (any(miss[, resp_pos, i])) {
        stop("Variable '", variables[i], "' has missing values at its restricted_times; ",
            "restricted_times must name genuinely observed time points for every sample.")
      }
    }
  }
  # distribution of the cells with neither a prior nor a likelihood term (see missing_data_update.R)
  ctx$missing_fallback <- ObservedFallback(D, ordinal_index)
  if (any_missing) D <- InitialImputation(D, init_min_obs)
  if (any_missing && !is.null(bounds_std)) D <- ClipImputed(D, miss, bounds_std)

  unit <- if (model == "GH") "subject" else "time"
  us <- UnitSufficientStats(D, unit, if (model == "GH") unit_of_sample else NULL)
  restricted_us <- BuildRestrictedUS(D, unit, if (model == "GH") unit_of_sample else NULL, k, restricted_idx, restricted_predictor_pos)
  shared_partition <- function(v) if (model == "GH") v else rep(1L, n_time)
  # Restricted variables always use a single segment (no changepoints ever proposed for them, see the
  # per-outcome loop below); GH shares the current allocation `v` like every other outcome.
  restricted_time_partition <- function(usr) rep(1L, usr$n_units)

  thr <- if (!is.null(fixed_thr_positions)) fixed_thr_positions else integer(0)
  v <- if (continuous) SegmentIndexFromChangepoints(thr, n_units) else
    switch(init_allocation, separate = seq_len(n_units), single = rep(1L, n_units),
           random = { g <- max(2L, round(sqrt(n_units))); a <- sample.int(g, n_units, replace = TRUE); match(a, sort(unique(a))) })
  agg_shared <- if (model == "NH") NULL else AggregateStats(us, shared_partition(v))
  H0 <- if (model == "GH") max(v) else 1L

  states <- lapply(seq_len(k), function(i) {
    list(parents = if (!is.null(fixed_parents[[i]])) fixed_parents[[i]] else InitialParents(i, ctx),
         mu = numeric(p), beta = matrix(0, H0, p), sigma2 = 1, delta2 = 1, changepoints = integer(0))
  })
  agg <- if (model == "NH") lapply(seq_len(k), function(i) AggregateStats(us, rep(1L, n_time))) else NULL
  restricted_agg <- BuildRestrictedAgg(restricted_us, restricted_idx, if (model == "GH") v else restricted_time_partition)

  store <- lapply(seq_len(k), function(i) {
    list(edges = matrix(0L, epochs, k, dimnames = list(NULL, variables)),
         mu = matrix(0, epochs, p, dimnames = list(NULL, c("1", variables))),
         sigma2 = numeric(epochs), delta2 = numeric(epochs),
         beta = vector("list", epochs), changepoints = vector("list", epochs))
  })
  allocation <- if (model == "GH") matrix(0L, epochs, N) else NULL
  threshold_store <- if (continuous) vector("list", epochs) else NULL
  missing_samples <- if (any_missing) matrix(NA_real_, n_blocks, nrow(miss_index)) else NULL
  has_ordinal <- !is.null(ord$info)
  cutpoint_store <- if (has_ordinal) setNames(lapply(ord$info, function(x) {
    n_present <- length(unique(x$rank[!is.na(x$rank)]))
    matrix(NA_real_, n_blocks, max(0L, n_present - 1L))
  }), names(ord$info)) else NULL
  cutpoint_upper_store <- cutpoint_store
  ordinal_std_store <- if (has_ordinal) list(
    mean = matrix(NA_real_, n_blocks, length(ord$info), dimnames = list(NULL, names(ord$info))),
    sd = matrix(NA_real_, n_blocks, length(ord$info), dimnames = list(NULL, names(ord$info)))
  ) else NULL

  segment_of <- switch(model,
    DBN = function(j, s, t) rep(1L, length(s)),
    NH = function(j, s, t) SegmentIndexFromChangepoints(states[[j]]$changepoints, n_time)[t],
    GH = function(j, s, t) v[unit_of_sample[s]])

  it <- 0L
  tm <- c(parents = 0, changepoints = 0, parameters = 0, missing = 0)   # seconds per block of the sampler (fit$timing)
  now <- function() proc.time()[[3L]]
  for (block in seq_len(n_blocks)) {
    for (e in seq_len(imputation_period)) {
      it <- it + 1L
      for (i in seq_len(k)) {
        st <- states[[i]]
        restricted_i <- !is.null(restricted_agg[[i]])
        agg_i <- if (restricted_i) restricted_agg[[i]] else if (model == "NH") agg[[i]] else agg_shared

        t_a <- now()
        if (is.null(fixed_parents[[i]])) st <- UpdateParentSet(st, i, agg_i, ctx)
        t_b <- now(); tm[["parents"]] <- tm[["parents"]] + (t_b - t_a)
        if (model == "NH" && !restricted_i) {
          upd <- UpdateChangepoints(st, i, agg_i, us, ctx)
          st <- upd$state; agg_i <- upd$agg; agg[[i]] <- agg_i
        }
        t_c <- now(); tm[["changepoints"]] <- tm[["changepoints"]] + (t_c - t_b)

        if (isTRUE(ctx$coupling) && isTRUE(ctx$resample_mu_every_iteration)) {
          idx <- c(1L, st$parents + 1L)
          post <- MuPosterior(agg_i, i, idx, st$sigma2, st$delta2, ctx$mu_prior_mean, ctx$mu_prior_cov)
          st$mu <- numeric(ctx$p)
          st$mu[idx] <- SampleMu(post)
        }

        st <- UpdateParameters(st, i, agg_i, ctx)
        tm[["parameters"]] <- tm[["parameters"]] + (now() - t_c)
        states[[i]] <- st

        store[[i]]$edges[it, st$parents] <- 1L
        store[[i]]$mu[it, ] <- st$mu
        store[[i]]$sigma2[it] <- st$sigma2
        store[[i]]$delta2[it] <- st$delta2
        store[[i]]$beta[[it]] <- st$beta
        store[[i]]$changepoints[[it]] <- st$changepoints
      }
      if (model == "GH") allocation[it, ] <- v[unit_of_sample]
      if (continuous) threshold_store[[it]] <- thr
    }

    if (any_missing || has_ordinal) {
      t_m <- now()
      if (any_missing) D <- ImputeMissingValues(D, miss, states, segment_of, ctx$missing_prior_mean, ctx$missing_prior_var, bounds_std,
                                                ctx$missing_fallback)
      if (has_ordinal) {
        resampled <- ResampleOrdinalLatents(D, ord$info, states, segment_of, ctx$missing_prior_mean, ctx$missing_prior_var)
        D <- resampled$D
        std_ord <- StandardizeOrdinalColumns(D, ord$info)
        D <- std_ord$D
        for (v_name in names(ord$info)) {
          cutpoint_store[[v_name]][block, ] <- resampled$cutpoints[[v_name]]
          cutpoint_upper_store[[v_name]][block, ] <- resampled$cutpoints_upper[[v_name]]
          ordinal_std_store$mean[block, v_name] <- std_ord$mean[[v_name]]
          ordinal_std_store$sd[block, v_name] <- std_ord$sd[[v_name]]
        }
      }
      tm[["missing"]] <- tm[["missing"]] + (now() - t_m)
      us <- UnitSufficientStats(D, unit, if (model == "GH") unit_of_sample else NULL)
      restricted_us <- BuildRestrictedUS(D, unit, if (model == "GH") unit_of_sample else NULL, k, restricted_idx, restricted_predictor_pos)
      if (model == "NH") {
        agg <- lapply(seq_len(k), function(i) AggregateStats(us, SegmentIndexFromChangepoints(states[[i]]$changepoints, n_time)))
      } else {
        agg_shared <- AggregateStats(us, shared_partition(v))
      }
      restricted_agg <- BuildRestrictedAgg(restricted_us, restricted_idx, if (model == "GH") v else restricted_time_partition)
      if (any_missing) missing_samples[block, ] <- D[miss_index]
    }

    if (model == "GH") {
      for (e in seq_len(imputation_period)) {
        if (continuous) {
          if (is.null(fixed_thr_positions)) {
            upd <- UpdateThresholds(thr, us, states, sg, ctx, restricted_us)
            thr <- upd$thresholds
          }
          v <- SegmentIndexFromChangepoints(thr, n_units)
          agg_shared <- AggregateStats(us, v)
          restricted_agg <- BuildRestrictedAgg(restricted_us, restricted_idx, v)
          states <- ResampleGroupParameters(states, agg_shared, ctx, restricted_agg)
        } else {
          upd <- UpdateGroupAllocation(v, us, states, ctx, restricted_us)
          v <- upd$v; agg_shared <- upd$agg; states <- upd$states
          restricted_agg <- BuildRestrictedAgg(restricted_us, restricted_idx, v)
        }
      }
    }
    if (!is.null(verbose_every) && verbose_every > 0 && (block * imputation_period) %% verbose_every == 0) {
      cat("Epoch:", block * imputation_period, "\n")
    }
  }

  if (any_missing) {
    dimnames(miss_index) <- NULL
    miss_index <- data.frame(sample = arr$samples[miss_index[, 1]], time = arr$times[miss_index[, 2]],
                             variable = variables[miss_index[, 3]])
  }
  static_out <- if (is.null(sg)) NULL else c(sg[c("kind", "variables", "unit_of_sample")],
    if (continuous) list(values = sg$values, positions = sg$positions, bounds = sg$bounds, prior = sg$prior,
                         thresholds = lapply(threshold_store, ThresholdValues, values = sg$values))
    else list(units = sg$units))
  ordinal_out <- if (is.null(ord$info)) NULL else list(
    levels = ordinal, rank = setNames(lapply(ord$info, `[[`, "rank"), names(ord$info)),
    standardization = ordinal_std_store, cutpoints = cutpoint_store,
    cutpoints_upper = cutpoint_upper_store)
  structure(list(
    model = model, variables = variables, samples = arr$samples, times = arr$times,
    epochs = epochs, imputation_period = imputation_period,
    posterior = setNames(store, variables), allocation = allocation, static = static_out, ordinal = ordinal_out,
    missing = if (any_missing) list(entries = miss_index, samples = missing_samples) else NULL,
    completed_data = D, settings = ctx,
    standardization = list(mean = setNames(std_mean, variables), sd = setNames(std_sd, variables)),
    variable_bounds = bounds,
    fixed = list(structure = !is.null(fixed_structure), thresholds = !is.null(fixed_thresholds)),
    timing = Timing(tm, proc.time()[[3L]] - run_start)
  ), class = "lume_fit")
}
