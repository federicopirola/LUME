# Inference for new samples from a fitted LUME model: every parameter is held at what the training run learned
# (one posterior draw per retained iteration), and the entries to infer - the NA cells of `newdata` - are sampled
# from their full conditional distributions (the same FCD used for missing-value imputation during training), one
# Gibbs sweep per retained iteration. Observed entries are never modified. The result is a posterior predictive
# sample for every missing cell, mapped back to the original scale of the variable.
#
# fit        output of LUME_DBN / LUME_NH / LUME_GH / LUME_GH_static.
# newdata    long data.frame with the same columns as the training data (`sample_id`, `time_id` and every
#            fit$variables column; extra columns are ignored). A NA marks an entry to infer - a missing measurement
#            (a sample x time combination with no row at all is also treated as missing). Ordinal columns use the
#            original level labels (not ranks). This is inference, not forecasting: the time points must be exactly
#            the training ones (same number of time frames), for every model.
# static     data.frame with `sample_id` and the grouping variable(s) of a LUME_GH_static fit, one row per sample.
#            A sample missing from it, or with NA static values (or, for discrete grouping, a profile not seen in
#            training), is handled with the GLOBAL MEAN VECTOR mu of each regression instead of a group's own
#            coefficients - the vector the group-specific coefficients are centred on, i.e. the population-level
#            relationships. The same fallback applies to every sample of a LUME_GH fit (latent groups learned from the
#            trajectories cannot be assigned from static information) and when `static` is NULL. LUME_DBN and
#            LUME_NH have no groups, so `static` is ignored.
# burn_in, thin, n_draws   which posterior iterations are used, as in the rest of the package (RetainedIterations());
#            `n_draws` further subsamples them (evenly spaced) to that many draws, for speed.
# sweeps     Gibbs sweeps of the missing entries per retained iteration (default 1, as in training).
# warmup_sweeps   extra sweeps with the first retained iteration's parameters before recording, to move the chain
#            away from its initial values (0 for continuous standardised variables, the middle of the level's
#            interval for observed ordinal entries) - matters when many entries of a trajectory are missing.
# level      credible-interval level of the summary.
# variable_bounds   plausible ranges of continuous variables (named list of c(lower, upper) on the ORIGINAL scale, as in
#            the LUME_* functions); default the ones the model was trained with (fit$variable_bounds). Inferred
#            values of a bounded variable are drawn from the Gaussian full conditional truncated to the range, so
#            every draw (and the posterior mean/interval) lies inside it; observed values are never altered.
# ordinal_cutpoint  how a level boundary is placed inside the gap between the largest training latent of a level
#            and the smallest of the next one: "uniform" (default) draws it uniformly in the gap for each draw -
#            its full conditional under a flat prior (Albert & Chib, 1993) - so values falling in the gap are
#            shared between the two levels; "lower" puts it at the gap's lower end (the whole gap goes to the upper
#            level, slightly favouring it). Fits trained before the upper ends were saved always use "lower".
# missing_prior_mean, missing_prior_var   Gaussian prior of the imputed values, on the model's (standardised) scale;
#            default the ones used in training (fit$settings).
# baseline   prior of the t = 0 cells (the time point without a regression): "prior" (default) as in training,
#            i.e. N(missing_prior_mean, missing_prior_var), or with missing_prior_var = Inf the observed mean and
#            variance of each variable in the training data; "gaussian" a multivariate Gaussian fitted to
#            the training t = 0 values (with a mean linear in the static variables of a LUME_GH_static fit when
#            `static` is given), each missing t = 0 cell being drawn given the other t = 0 values of its sample
#            (see BaselineGaussian). "gaussian" matters when t = 0 is largely unobserved - e.g. a new patient
#            known only by static information, or interventional queries from t = 0.
#
# Interventions, do(X = x) (see intervention.R for the method):
# interventions  NULL (default: observational inference) or a named list, one element per intervention,
#            name = variable, element = list(value = , times = , samples = ) or just the value:
#              list(ventilation_support = list(value = "invasive", times = 3:13))
#              list(fio2 = 0.30)                                            # all times, all samples
#              list(ventilation_support = list(value = "non invasive", times = 0:2),   # dynamic regime
#                   ventilation_support = list(value = "invasive", times = 3:13))
#            `times` default all time points, `samples` all samples; `value` has length 1 or one per time point,
#            on the ORIGINAL scale (continuous, must lie within the plausible range) or as a level label (ordinal).
#            Intervened cells are fixed and cut from their parents' full conditionals; their children use them
#            as usual. Observed values at intervened cells are replaced.
# after_intervention  "drop" (default): observed values at times AFTER a sample's first intervened time point
#            (except the intervened cells) are set to NA and inferred - they happened under the factual
#            treatment, so conditioning on them would answer a counterfactual, not an interventional, question;
#            the history up to the first intervened time point is kept. "keep": condition on them anyway.
# intervention_latent  latent value of an intervened ordinal level, per retained iteration: "random" (default)
#            a standard Gaussian draw truncated to the level's interval; "mean" the mean of that distribution.
#
# Scales. Continuous variables were standardised with the training mean/sd when `standardize = TRUE` was used
# (fit$standardization); new values are standardised the same way before inference, and the draws are returned on
# the ORIGINAL scale. Ordinal variables are latent: each draw yields a latent value (on the model's standardised
# latent scale) and the ordinal LEVEL it falls in, obtained with the cutpoints saved during training
# (fit$ordinal$cutpoints, rescaled with fit$ordinal$standardization): the latent boundaries of the observed levels.
# An ordinal entry that IS observed in `newdata` constrains its latent value to that level's interval (truncated
# Gaussian, as in training) rather than being fixed, so its neighbours see a consistent latent state.
# Cutpoints and their standardisation are saved once per imputation block, and the parameters of block b were
# estimated on the scale left by block b - 1's standardisation (block 1: its own), which is the block used here.
#
# Returns an object of class "lume_prediction":
#   entries            data.frame (sample, time, variable, type = "continuous" | "ordinal") of the inferred cells
#   draws              matrix, one row per draw, one column per entry: original-scale values for continuous entries,
#                      the latent value (standardised latent scale) for ordinal ones
#   levels             character matrix (draws x entries), the ordinal level of every draw; NA for continuous entries
#   summary            entries + mean, sd, median, lower, upper (continuous: original scale; ordinal: latent scale)
#                      and, for ordinal entries, the modal `level` and its posterior probability `level_prob`
#   level_probabilities  long data.frame (sample, time, variable, level, probability) for the ordinal entries
#   completed_data     the input with every NA replaced by the posterior mean (continuous) / modal level (ordinal)
#   groups             samples x draws matrix of the group row used (NA = global mean vector used); NULL for DBN / NH
#   iterations         the training iterations used
#   interventions      data.frame (sample, time, variable, label) of the intervened cells (NULL if none); these
#                      cells are not entries, and appear in completed_data with their intervened value
PredictLUME <- function(fit, newdata, static = NULL, sample_id = "Sample_Id", time_id = "Time",
                        burn_in = 0.5, thin = 5, n_draws = NULL, sweeps = 1L, warmup_sweeps = 20L,
                        level = 0.95, missing_prior_mean = NULL, missing_prior_var = NULL, variable_bounds = NULL,
                        ordinal_cutpoint = c("uniform", "lower"), baseline = c("prior", "gaussian"),
                        interventions = NULL, after_intervention = c("drop", "keep"),
                        intervention_latent = c("random", "mean")) {
  ordinal_cutpoint <- match.arg(ordinal_cutpoint)
  baseline <- match.arg(baseline)
  after_intervention <- match.arg(after_intervention)
  intervention_latent <- match.arg(intervention_latent)
  if (!inherits(fit, "lume_fit")) stop("`fit` must be the output of a LUME_* function.")
  variables <- fit$variables
  k <- length(variables)
  absent <- setdiff(c(sample_id, time_id, variables), names(newdata))
  if (length(absent)) stop("`newdata` lacks column(s): ", paste(absent, collapse = ", "))
  if (is.null(missing_prior_mean)) missing_prior_mean <- fit$settings$missing_prior_mean
  if (is.null(missing_prior_var)) missing_prior_var <- fit$settings$missing_prior_var
  if (is.null(missing_prior_mean)) missing_prior_mean <- 0
  if (is.null(missing_prior_var)) missing_prior_var <- Inf

  keep <- RetainedIterations(fit, burn_in, thin)
  if (!is.null(n_draws) && n_draws < length(keep)) keep <- keep[unique(round(seq(1, length(keep), length.out = n_draws)))]
  R <- length(keep)

  ord_levels <- if (is.null(fit$ordinal)) NULL else fit$ordinal$levels
  ord_names <- names(ord_levels)
  ord_index <- match(ord_names, variables)
  if (!is.null(ord_levels)) newdata <- PrepareOrdinalColumns(ord_levels, newdata)
  arr <- LongToDataArray(newdata, sample_id, time_id, variables)
  D <- arr$D
  N <- dim(D)[1]; n_time <- dim(D)[2] - 1L; p <- k + 1L
  if (!isTRUE(all.equal(as.numeric(arr$times), as.numeric(fit$times)))) {
    stop("`newdata` must have the same time points as the training data (", paste(range(fit$times), collapse = "-"),
         "): PredictLUME infers missing entries, it does not extend the time frame.")
  }

  # Standardise the continuous variables with the TRAINING mean/sd; remember the original-scale mapping.
  D_original <- D
  std_mean <- fit$standardization$mean; std_sd <- fit$standardization$sd
  scale_mean <- rep(0, k); scale_sd <- rep(1, k)
  for (v in setdiff(seq_len(k), ord_index)) {
    if (!is.null(std_mean) && !is.na(std_mean[v])) {
      scale_mean[v] <- std_mean[v]; scale_sd[v] <- std_sd[v]
      D[, , v] <- (D[, , v] - std_mean[v]) / std_sd[v]
    }
  }

  # Plausible ranges on the standardised scale (NULL = none).
  bounds_orig <- if (is.null(variable_bounds)) fit$variable_bounds else VariableBoundsSetup(variable_bounds, variables, ord_index)
  bounds_std <- NULL
  if (!is.null(bounds_orig)) {
    CheckObservedWithinBounds(D_original, bounds_orig, variables)
    bounds_std <- StandardizeBounds(bounds_orig, std_mean, std_sd)
  }

  # Interventions: fix the intervened cells (D: standardised value / ordinal rank; D_original: original value /
  # rank), optionally drop the observations that follow the first intervened time point of each sample.
  do_cells <- InterventionCells(interventions, variables, ord_levels, arr$samples, arr$times, bounds_orig)
  do_mask <- NULL
  if (!is.null(do_cells)) {
    do_mask <- array(FALSE, dim(D))
    idx <- cbind(do_cells$s, do_cells$tpos, do_cells$i)
    do_mask[idx] <- TRUE
    if (after_intervention == "drop") {
      t0 <- tapply(do_cells$tpos, do_cells$s, min)
      later <- array(FALSE, dim(D))
      for (j in seq_along(t0)) {
        if (t0[j] <= n_time) later[as.integer(names(t0)[j]), (t0[j] + 1L):(n_time + 1L), ] <- TRUE
      }
      dropped <- later & !do_mask & !is.na(D)
      if (any(dropped)) {
        message(sum(dropped), " observed value(s) after the first intervened time point set to NA and inferred ",
                "(after_intervention = \"drop\").")
        D[dropped] <- NA; D_original[dropped] <- NA
      }
    }
    replaced <- !is.na(D_original[idx]) & D_original[idx] != do_cells$value
    if (any(replaced)) message(sum(replaced), " observed value(s) replaced by the intervention.")
    D_original[idx] <- do_cells$value
    D[idx] <- ifelse(do_cells$i %in% ord_index, do_cells$value,
                     (do_cells$value - scale_mean[do_cells$i]) / scale_sd[do_cells$i])
  }

  # Ordinal bookkeeping: observed ranks, levels present in training, bounds of every level per iteration.
  miss <- is.na(D)
  ord <- lapply(seq_along(ord_names), function(m) {
    v <- ord_names[m]; i <- ord_index[m]
    rank <- matrix(D[, , i], N, n_time + 1L)   # keep a matrix also for a single sample
    present <- sort(unique(fit$ordinal$rank[[v]][!is.na(fit$ordinal$rank[[v]])]))
    bad <- !is.na(rank) & !(rank %in% present)
    if (any(bad)) stop("Ordinal variable '", v, "' has level(s) never observed in training (",
                       paste(ord_levels[[v]][unique(rank[bad])], collapse = ", "), "): no cutpoints define them.")
    list(name = v, index = i, rank = rank, present = present, labels = ord_levels[[v]])
  })
  names(ord) <- ord_names
  # Cutpoints of iteration `it` on the standardised latent scale. Between the largest training latent of a level
  # (fit$ordinal$cutpoints) and the smallest of the next one (fit$ordinal$cutpoints_upper) no boundary is
  # identified by the data: "uniform" draws the boundary uniformly in that gap (its full conditional under a flat
  # prior), "lower" puts it at the gap's lower end, which assigns the whole gap to the upper level.
  if (ordinal_cutpoint == "uniform" && length(ord_names) && is.null(fit$ordinal$cutpoints_upper)) {
    message("This fit does not store the upper ends of the cutpoint gaps (trained before they were saved): ",
            "using ordinal_cutpoint = \"lower\".")
    ordinal_cutpoint <- "lower"
  }
  CutsStd <- function(m, it) {
    v <- ord_names[m]
    cp <- fit$ordinal$cutpoints[[v]]
    b <- min(nrow(cp), max(1L, ceiling(it / fit$imputation_period) - 1L))
    cut <- cp[b, ]
    if (ordinal_cutpoint == "uniform") cut <- cut + runif(length(cut)) * (fit$ordinal$cutpoints_upper[[v]][b, ] - cut)
    (cut - fit$ordinal$standardization$mean[b, v]) / fit$ordinal$standardization$sd[b, v]
  }

  # Group of every new sample under every retained iteration (GH family); NA = use the global mean vector.
  groups <- NULL
  if (identical(fit$model, "GH")) {
    if (!is.null(fit$static) && !is.null(static)) {
      sv <- fit$static$variables
      if (!all(c(sample_id, sv) %in% names(static))) {
        stop("`static` must contain '", sample_id, "' and the grouping variable(s): ", paste(sv, collapse = ", "))
      }
      row <- match(arr$samples, static[[sample_id]])
      groups <- AssignStaticGroups(fit, static[row, sv, drop = FALSE], iterations = keep)
    } else {
      message("No static information used (", if (is.null(fit$static)) "latent-group fit" else "`static` is NULL",
              "): the global mean vectors replace the group-specific coefficients.")
      groups <- matrix(NA_integer_, N, R)
    }
    if (anyNA(groups) && !all(is.na(groups))) message(sum(rowSums(is.na(groups)) > 0), " of ", N,
                               " sample(s) have no assignable group: global mean vectors are used for them.")
  }

  # Cells to infer, and the update plan (entries of each variable split by time parity, as in training).
  entry_idx <- which(miss, arr.ind = TRUE)
  entry_idx <- entry_idx[order(entry_idx[, 3], entry_idx[, 1], entry_idx[, 2]), , drop = FALSE]
  n_entry <- nrow(entry_idx)
  if (n_entry == 0) stop("`newdata` has no missing entry to infer.")
  entry_var <- entry_idx[, 3]
  is_ord_entry <- entry_var %in% ord_index
  plan <- lapply(seq_len(k), function(i) {
    m <- match(i, ord_index)
    mask <- if (is.na(m)) matrix(miss[, , i], N, n_time + 1L) else
      if (is.null(do_mask)) matrix(TRUE, N, n_time + 1L) else !matrix(do_mask[, , i], N, n_time + 1L)
    e <- which(mask, arr.ind = TRUE)
    if (nrow(e) == 0) return(NULL)
    lapply(0:1, function(parity) {
      sel <- (e[, 2] - 1L) %% 2L == parity
      if (!any(sel)) return(NULL)
      s <- e[sel, 1]; t <- e[sel, 2] - 1L
      pos <- if (is.na(m)) NULL else match(ord[[m]]$rank[cbind(s, t + 1L)], ord[[m]]$present)
      list(s = s, t = t, pos = pos)
    })
  })

  # Initial completion: 0 (the standardised mean) for missing entries, the interval midpoint for observed ordinal ones.
  for (m in seq_along(ord)) {
    cut0 <- CutsStd(m, keep[1])
    lower <- c(-Inf, cut0); upper <- c(cut0, Inf)
    mid <- ifelse(is.finite(lower) & is.finite(upper), (lower + upper) / 2, ifelse(is.finite(upper), upper - 1, lower + 1))
    pos <- match(ord[[m]]$rank, ord[[m]]$present)
    x <- matrix(0, N, n_time + 1L); obs <- !is.na(pos); x[obs] <- mid[pos[obs]]
    D[, , ord[[m]]$index] <- x
  }
  for (i in setdiff(seq_len(k), ord_index)) D[, , i][miss[, , i]] <- 0
  if (!is.null(bounds_std)) D <- ClipImputed(D, miss, bounds_std)

  # Intervened ordinal cells: latent value inside the intervened level's interval, per retained iteration.
  do_ord <- lapply(seq_along(ord), function(m) {
    if (is.null(do_cells)) return(NULL)
    c <- do_cells[do_cells$i == ord[[m]]$index, , drop = FALSE]
    if (nrow(c) == 0) return(NULL)
    list(s = c$s, tpos = c$tpos, pos = match(c$value, ord[[m]]$present))
  })
  SetIntervened <- function(D, cuts) {
    for (m in seq_along(ord)) {
      c <- do_ord[[m]]
      if (is.null(c)) next
      lower <- c(-Inf, cuts[[m]])[c$pos]; upper <- c(cuts[[m]], Inf)[c$pos]
      D[cbind(c$s, c$tpos, ord[[m]]$index)] <- if (intervention_latent == "random") RTruncNorm(0, 1, lower, upper) else
        TruncStdNormMean(lower, upper)
    }
    D
  }

  # Prior of the updated cells: that of training, or the conditional baseline Gaussian at t = 0.
  base <- if (baseline == "gaussian") BaselineGaussian(fit, static, arr$samples, sample_id,
    if (is.null(do_mask)) matrix(FALSE, N, k) else matrix(do_mask[, 1, ], N, k)) else NULL
  PriorOf <- function(D, i, blk) {
    if (is.null(base) || !any(blk$t == 0L)) return(list(mean = missing_prior_mean, var = missing_prior_var))
    n <- length(blk$s)
    pm <- rep(missing_prior_mean, n); pv <- rep(missing_prior_var, n)
    z <- blk$t == 0L
    bc <- BaselineConditional(base, D, blk$s[z], i)
    pm[z] <- bc$mean; pv[z] <- bc$var
    list(mean = pm, var = pv)
  }

  StatesAt <- function(it, r) {
    states <- lapply(variables, function(v) {
      post <- fit$posterior[[v]]
      list(parents = which(post$edges[it, ] == 1L),
           beta = rbind(post$beta[[it]], post$mu[it, ]),   # last row: global mean vector (unknown group)
           sigma2 = post$sigma2[it])
    })
    segment_of <- switch(fit$model,
      DBN = function(j, s, t) rep(1L, length(s)),
      NH = {
        seg <- lapply(variables, function(v) SegmentIndexFromChangepoints(fit$posterior[[v]]$changepoints[[it]], n_time))
        function(j, s, t) seg[[j]][t]
      },
      GH = {
        g <- groups[, r]
        function(j, s, t) { gs <- g[s]; ifelse(is.na(gs), nrow(states[[j]]$beta), gs) }
      })
    list(states = states, segment_of = segment_of,
         children = lapply(seq_len(k), function(i) which(vapply(states, function(st) i %in% st$parents, logical(1)))))
  }

  Sweep <- function(D, cuts, ctx) {
    for (i in seq_len(k)) {
      m <- match(i, ord_index)
      cut <- if (is.na(m)) NULL else cuts[[m]]
      for (blk in plan[[i]]) {
        if (is.null(blk)) next
        pr <- PriorOf(D, i, blk)
        fc <- MissingFullConditional(D, i, blk$s, blk$t, ctx$states, ctx$children[[i]], ctx$segment_of,
                                     pr$mean, pr$var, cut = do_mask,
                                     t0_prior = if (is.null(fit$settings$missing_t0_prior)) c(0, 1) else
                                       fit$settings$missing_t0_prior[i, ])
        if (is.na(m)) {
          D[cbind(blk$s, blk$t + 1L, i)] <- if (!is.null(bounds_std) && any(is.finite(bounds_std[i, ]))) {
            RTruncNorm(fc$mean, sqrt(fc$var), bounds_std[i, 1], bounds_std[i, 2])
          } else rnorm(length(blk$s), fc$mean, sqrt(fc$var))
        } else {
          lower <- c(-Inf, cut)[blk$pos]; upper <- c(cut, Inf)[blk$pos]
          lower[is.na(blk$pos)] <- -Inf; upper[is.na(blk$pos)] <- Inf
          D[cbind(blk$s, blk$t + 1L, i)] <- RTruncNorm(fc$mean, sqrt(fc$var), lower, upper)
        }
      }
    }
    D
  }

  ctx0 <- StatesAt(keep[1], 1L)
  cuts0 <- lapply(seq_along(ord), CutsStd, it = keep[1])
  D <- SetIntervened(D, cuts0)
  for (w in seq_len(warmup_sweeps)) D <- Sweep(D, cuts0, ctx0)

  draws <- matrix(NA_real_, R, n_entry)
  levels_draws <- matrix(NA_character_, R, n_entry)
  for (r in seq_len(R)) {
    it <- keep[r]
    ctx <- StatesAt(it, r)
    cuts <- lapply(seq_along(ord), CutsStd, it = it)   # one cutpoint draw per retained iteration, used for both
    D <- SetIntervened(D, cuts)
    for (w in seq_len(sweeps)) D <- Sweep(D, cuts, ctx) # observed-level truncation and level assignment
    x <- D[entry_idx]
    for (m in seq_along(ord)) {
      cols <- which(entry_var == ord[[m]]$index)
      if (length(cols) == 0) next
      lev_pos <- 1L + findInterval(x[cols], cuts[[m]], left.open = TRUE)
      levels_draws[r, cols] <- ord[[m]]$labels[ord[[m]]$present[lev_pos]]
    }
    draws[r, ] <- ifelse(is_ord_entry, x, x * scale_sd[entry_var] + scale_mean[entry_var])
  }

  entries <- data.frame(sample = arr$samples[entry_idx[, 1]], time = arr$times[entry_idx[, 2]],
                        variable = variables[entry_var], type = ifelse(is_ord_entry, "ordinal", "continuous"),
                        stringsAsFactors = FALSE)
  a <- (1 - level) / 2
  summ <- cbind(entries,
                mean = colMeans(draws), sd = apply(draws, 2, sd), median = apply(draws, 2, median),
                lower = apply(draws, 2, quantile, probs = a), upper = apply(draws, 2, quantile, probs = 1 - a))
  rownames(summ) <- NULL
  summ$level <- NA_character_; summ$level_prob <- NA_real_
  prob_rows <- list()
  for (m in seq_along(ord)) {
    labs <- ord[[m]]$labels[ord[[m]]$present]
    for (c in which(entry_var == ord[[m]]$index)) {
      tab <- tabulate(match(levels_draws[, c], labs), nbins = length(labs)) / R
      summ$level[c] <- labs[which.max(tab)]; summ$level_prob[c] <- max(tab)
      prob_rows[[length(prob_rows) + 1L]] <- data.frame(sample = entries$sample[c], time = entries$time[c],
        variable = entries$variable[c], level = labs, probability = tab, stringsAsFactors = FALSE)
    }
  }
  level_probabilities <- if (length(prob_rows)) do.call(rbind, prob_rows) else NULL

  # Completed data: observed values as given, inferred cells at their posterior mean / modal level.
  Dc <- D_original
  Dc[entry_idx] <- ifelse(is_ord_entry, NA_real_, summ$mean)
  completed <- DataArrayToLong(Dc, sample_id, time_id, samples = arr$samples, times = arr$times)
  for (m in seq_along(ord)) {
    labs_all <- ord[[m]]$labels
    col <- labs_all[ord[[m]]$rank]                       # N x (T+1) labels, NA where missing
    dim(col) <- dim(ord[[m]]$rank)
    for (c in which(entry_var == ord[[m]]$index)) col[entry_idx[c, 1], entry_idx[c, 2]] <- summ$level[c]
    completed[[ord[[m]]$name]] <- as.vector(col)
  }

  structure(list(entries = entries, draws = draws, levels = levels_draws, summary = summ,
                 level_probabilities = level_probabilities, completed_data = completed,
                 groups = groups, iterations = keep, samples = arr$samples, times = arr$times,
                 variables = variables, model = fit$model, baseline = baseline,
                 interventions = if (is.null(do_cells)) NULL else do_cells[c("sample", "time", "variable", "label")]),
            class = "lume_prediction")
}
