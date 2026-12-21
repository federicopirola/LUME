# Posterior summaries of a fitted `lume_fit` object (output of LUME_DBN, LUME_NH or LUME_GH).

# Indices of the iterations kept after burn-in and thinning (default: discard the first half, keep every 5th).
RetainedIterations <- function(fit, burn_in = 0.5, thin = 5) {
  first <- if (burn_in < 1) floor(fit$epochs * burn_in) + 1L else burn_in + 1L
  seq(first, fit$epochs, by = thin)
}

# k x k matrix of posterior edge inclusion probabilities, rows = children, columns = parents.
# `fit` may also be a list of fits (independent chains), in which case the chains are pooled.
EdgeInclusionProbabilities <- function(fit, burn_in = 0.5, thin = 5) {
  if (!inherits(fit, "lume_fit")) {
    return(Reduce(`+`, lapply(fit, EdgeInclusionProbabilities, burn_in = burn_in, thin = thin)) / length(fit))
  }
  keep <- RetainedIterations(fit, burn_in, thin)
  out <- t(vapply(fit$variables, function(v) colMeans(fit$posterior[[v]]$edges[keep, , drop = FALSE]),
                  numeric(length(fit$variables))))
  dimnames(out) <- list(child = fit$variables, parent = fit$variables)
  out
}

# Array of sampled adjacency matrices, dim = c(child, parent, iteration).
EdgeSampleArray <- function(fit) {
  k <- length(fit$variables)
  out <- array(0L, dim = c(k, k, fit$epochs), dimnames = list(fit$variables, fit$variables, NULL))
  for (i in seq_len(k)) out[i, , ] <- t(fit$posterior[[i]]$edges)
  out
}

# Posterior probability that a changepoint is located at each transition 2..T (outcome-specific, NH only).
ChangepointProbabilities <- function(fit, outcome, burn_in = 0.5, thin = 5) {
  keep <- RetainedIterations(fit, burn_in, thin)
  cps <- fit$posterior[[outcome]]$changepoints[keep]
  positions <- 2:(length(fit$times) - 1L)
  counts <- tabulate(unlist(cps), nbins = max(positions))[positions]
  setNames(counts / length(keep), positions)
}

NumberOfChangepoints <- function(fit, outcome, burn_in = 0.5, thin = 5) {
  keep <- RetainedIterations(fit, burn_in, thin)
  table(lengths(fit$posterior[[outcome]]$changepoints[keep])) / length(keep)
}

# Number of groups per iteration and pairwise co-allocation probabilities (GH only).
GroupSummary <- function(fit, burn_in = 0.5, thin = 5) {
  keep <- RetainedIterations(fit, burn_in, thin)
  alloc <- fit$allocation[keep, , drop = FALSE]
  N <- ncol(alloc)
  co <- matrix(0, N, N)
  for (r in seq_len(nrow(alloc))) co <- co + outer(alloc[r, ], alloc[r, ], `==`)
  list(n_groups = apply(alloc, 1, max), co_allocation = co / nrow(alloc),
       samples = fit$samples)
}

# Same idea as GroupSummary(), but for a discrete static grouping (LUME_GH_static): every sample with the
# same profile (combination of the static variable(s)) is always in the same group by construction, so the
# co-allocation is collapsed to one row/column per DISTINCT PROFILE instead of per sample - far more compact
# (the number of profiles, not of samples) and free of the redundant identical rows a sample-level summary
# would have. Group co-allocation (rather than the raw group label of one iteration) is the meaningful summary
# here because group labels are not identified across iterations (label switching): "profile A and profile B
# were in the same group in 90% of the retained iterations" is a well-defined statement, "profile A was in
# group 2" is not.
ProfileGroupSummary <- function(fit, burn_in = 0.5, thin = 5) {
  if (is.null(fit$static) || fit$static$kind != "discrete") stop("Not a discrete static grouping fit.")
  keep <- RetainedIterations(fit, burn_in, thin)
  alloc <- fit$allocation[keep, , drop = FALSE]
  unit <- fit$static$unit_of_sample
  P <- max(unit)
  rep_idx <- match(seq_len(P), unit)
  a <- alloc[, rep_idx, drop = FALSE]
  co <- matrix(0, P, P)
  for (r in seq_len(nrow(a))) co <- co + outer(a[r, ], a[r, ], `==`)
  co <- co / nrow(a)
  labels <- apply(fit$static$units, 1, paste, collapse = ".")
  dimnames(co) <- list(labels, labels)
  list(n_groups = apply(alloc, 1, max), profile_sizes = setNames(tabulate(unit, P), labels),
       co_allocation = co, profile_labels = labels)
}

# Posterior mean and equal-tailed credible interval of every imputed value.
MissingValueSummary <- function(fit, burn_in = 0.5, level = 0.95) {
  if (is.null(fit$missing)) return(NULL)
  n_blocks <- nrow(fit$missing$samples)
  first <- if (burn_in < 1) floor(n_blocks * burn_in) + 1L else burn_in + 1L
  draws <- fit$missing$samples[first:n_blocks, , drop = FALSE]
  a <- (1 - level) / 2
  cbind(fit$missing$entries,
        mean = colMeans(draws),
        lower = apply(draws, 2, quantile, probs = a),
        upper = apply(draws, 2, quantile, probs = 1 - a))
}

# Empirical coverage of the credible intervals of the imputed values against the true data (long data.frame).
MissingValueCoverage <- function(fit, true_data, sample_id = "Sample_Id", time_id = "Time", burn_in = 0.5, level = 0.95) {
  summ <- MissingValueSummary(fit, burn_in, level)
  key <- match(paste(summ$sample, summ$time), paste(true_data[[sample_id]], true_data[[time_id]]))
  truth <- vapply(seq_len(nrow(summ)), function(r) true_data[[as.character(summ$variable[r])]][key[r]], numeric(1))
  summ$truth <- truth
  list(coverage = mean(truth >= summ$lower & truth <= summ$upper),
       rmse = sqrt(mean((truth - summ$mean)^2)), details = summ)
}

# Posterior samples of the coefficients of one outcome, one matrix (iterations x covariates) per
# segment (NH) / group (GH) / overall (DBN), restricted to the retained iterations.
# For NH and GH the number of segments/groups varies across iterations; only iterations with
# `n_segments` segments (default: the most frequent value) are returned.
CoefficientSamples <- function(fit, outcome, burn_in = 0.5, thin = 5, n_segments = NULL) {
  keep <- RetainedIterations(fit, burn_in, thin)
  betas <- fit$posterior[[outcome]]$beta[keep]
  H <- vapply(betas, nrow, integer(1))
  if (is.null(n_segments)) n_segments <- as.integer(names(which.max(table(H))))
  sel <- betas[H == n_segments]
  lapply(seq_len(n_segments), function(h) {
    out <- t(vapply(sel, function(b) b[h, ], numeric(ncol(sel[[1]]))))
    colnames(out) <- c("1", fit$variables)
    out
  })
}

# Internal: for one outcome, the structural configuration used by every retained iteration - the changepoint
# set (NH, per outcome), the shared threshold set (continuous static grouping), or the shared partition up to
# relabelling (GH / discrete static grouping) - as a canonical string `key` (identical iff the configuration is
# the same), a human-readable `label`, and a `perm`: perm[[r]][h] is the RAW row of that iteration's beta matrix
# holding the h-th segment/group in CANONICAL order. For NH and continuous grouping there is no label-switching
# (segments/intervals are already ordered), so perm is the identity; for GH / discrete grouping, raw integer
# group labels are exchangeable across iterations, so perm relabels them by order of first appearance (over the
# sample/profile index) - two iterations with the same partition then get the same key regardless of which raw
# labels they happened to use, and beta rows can be stacked across iterations correctly.
#
# `groups[[r]]` is an H-length vector of per-canonical-group descriptions, used for the legend of
# PlotCoefficientPosteriorsByScenario(): the time range covered (NH), the value range of the static variable
# covered (continuous grouping), or the member profiles (discrete grouping) - NULL for plain GH, where group
# labels carry no information beyond "group h" (there is no interpretable axis to describe them by).
ScenarioInfo <- function(fit, outcome, keep) {
  set_key <- function(x) if (length(x) == 0) "none" else paste(sort(x), collapse = ",")
  if (identical(fit$model, "NH")) {
    cps <- fit$posterior[[outcome]]$changepoints[keep]
    n_time <- length(fit$times) - 1L
    key <- vapply(cps, set_key, character(1))
    label <- vapply(cps, function(x) if (length(x) == 0) "no changepoints" else
      paste("changepoints at", paste(sort(x), collapse = ", ")), character(1))
    perm <- lapply(cps, function(x) seq_len(length(x) + 1L))
    groups <- lapply(cps, function(x) {
      cp <- sort(x); lo <- c(1L, cp); hi <- c(cp - 1L, n_time)
      sprintf("t %s-%s", fit$times[lo + 1L], fit$times[hi + 1L])
    })
  } else if (!is.null(fit$static) && fit$static$kind == "continuous") {
    th <- fit$static$thresholds[keep]
    var_name <- fit$static$variables
    key <- vapply(th, set_key, character(1))
    label <- vapply(th, function(x) if (length(x) == 0) "no thresholds" else
      paste("thresholds at", paste(round(sort(x), 3), collapse = ", ")), character(1))
    perm <- lapply(th, function(x) seq_len(length(x) + 1L))
    groups <- lapply(th, function(x) {
      v <- sort(x); H <- length(v) + 1L; lo <- c(-Inf, v); hi <- c(v, Inf)
      vapply(seq_len(H), function(h) {
        if (h == 1) sprintf("%s <= %s", var_name, round(hi[h], 3))
        else if (h == H) sprintf("%s > %s", var_name, round(lo[h], 3))
        else sprintf("%s < %s <= %s", round(lo[h], 3), var_name, round(hi[h], 3))
      }, character(1))
    })
  } else if (!is.null(fit$allocation)) {
    alloc <- fit$allocation[keep, , drop = FALSE]
    profile_labels <- NULL
    if (!is.null(fit$static) && fit$static$kind == "discrete") {
      rep_idx <- match(seq_len(max(fit$static$unit_of_sample)), fit$static$unit_of_sample)
      alloc <- alloc[, rep_idx, drop = FALSE]
      profile_labels <- apply(fit$static$units, 1, paste, collapse = ".")
    }
    perm <- lapply(seq_len(nrow(alloc)), function(r) unique(alloc[r, ]))
    key <- vapply(seq_len(nrow(alloc)), function(r) paste(match(alloc[r, ], perm[[r]]), collapse = ","), character(1))
    label <- vapply(seq_len(nrow(alloc)), function(r) sprintf("%d groups (partition %s)", length(perm[[r]]), key[r]), character(1))
    groups <- if (is.null(profile_labels)) NULL else lapply(seq_len(nrow(alloc)), function(r) {
      canon <- match(alloc[r, ], perm[[r]])
      vapply(seq_len(length(perm[[r]])), function(h) paste(profile_labels[canon == h], collapse = ", "), character(1))
    })
  } else {
    stop("This fit has one fixed structure (no changepoints, thresholds or groups): scenario-based summaries do not apply.")
  }
  list(key = key, label = label, perm = perm, groups = groups)
}

# Same as CoefficientSamples(), but conditions on the EXACT structural configuration of each retained iteration
# (see ScenarioInfo()) instead of pooling every iteration that happens to share the same segment/group COUNT.
# Useful when the posterior visits a handful of genuinely distinct, recurring configurations - e.g. two
# alternative threshold sets with the same number of thresholds, which CoefficientSamples() would silently pool
# together even though they imply different coefficients.
#
# Returns a list of scenarios ordered by decreasing posterior probability (among the retained iterations), each
# with $configuration (human-readable), $probability, $n_iterations, $beta (same shape as CoefficientSamples():
# one iterations x covariates matrix per segment/group, in canonical order), and $groups (an H-length vector of
# per-group descriptions - see ScenarioInfo() - or NULL for plain GH).
#
# `min_probability` drops scenarios visited too rarely to summarise usefully; `top` further caps their number.
# When the configuration is scattered across many near-unique values instead of a few recurring ones (so
# `min_probability` keeps almost nothing), CoefficientSamples() - which pools by count rather than exact
# configuration - is the more useful summary.
CoefficientSamplesByScenario <- function(fit, outcome, burn_in = 0.5, thin = 5, min_probability = 0.05, top = NULL) {
  keep <- RetainedIterations(fit, burn_in, thin)
  info <- ScenarioInfo(fit, outcome, keep)
  betas <- fit$posterior[[outcome]]$beta[keep]
  tab <- sort(table(info$key), decreasing = TRUE)
  tab <- tab[tab / length(keep) >= min_probability]
  if (!is.null(top)) tab <- head(tab, top)
  if (length(tab) == 0) stop("No scenario reaches min_probability; lower it, or check burn_in/thin.")
  lapply(names(tab), function(k) {
    idx <- which(info$key == k)
    H <- length(info$perm[[idx[1]]])
    beta_h <- lapply(seq_len(H), function(h) {
      out <- t(vapply(idx, function(r) betas[[r]][info$perm[[r]][h], ], numeric(ncol(betas[[idx[1]]]))))
      colnames(out) <- c("1", fit$variables)
      out
    })
    list(configuration = info$label[[idx[1]]], probability = unname(tab[[k]]) / length(keep),
         n_iterations = unname(tab[[k]]), beta = beta_h,
         groups = if (is.null(info$groups)) NULL else info$groups[[idx[1]]])
  })
}

# Posterior probability of a threshold at every candidate value of a continuous static variable
# (LUME_GH_static). A threshold at value z separates the samples with Z <= z from the samples above z.
ThresholdProbabilities <- function(fit, burn_in = 0.5, thin = 5) {
  if (is.null(fit$static) || fit$static$kind != "continuous") stop("Not a continuous static grouping fit.")
  keep <- RetainedIterations(fit, burn_in, thin)
  vals <- fit$static$values[fit$static$positions - 1L]
  hits <- unlist(lapply(fit$static$thresholds[keep], function(ph) match(ph, vals)))
  data.frame(value = vals, probability = tabulate(hits, nbins = length(vals)) / length(keep))
}

# Groups of new samples from their static values under the sampled groupings (LUME_GH_static).
# `new_static`: data.frame (or vector for a continuous variable) with the static variable(s);
# returns a matrix (new samples x iterations) of group labels (NA for an unseen discrete profile).
AssignStaticGroups <- function(fit, new_static, iterations = fit$epochs) {
  st <- fit$static
  if (is.null(st)) stop("Fit without static grouping.")
  if (st$kind == "continuous") {
    z <- if (is.data.frame(new_static)) new_static[[st$variables]] else new_static
    out <- vapply(iterations, function(it) 1L + findInterval(z, st$thresholds[[it]], left.open = TRUE), integer(length(z)))
    return(matrix(out, nrow = length(z)))
  }
  key <- function(d) do.call(paste, c(lapply(d[st$variables], as.character), sep = "\r"))
  unit <- match(key(new_static), key(st$units))
  out <- vapply(iterations, function(it) {
    unit_group <- tapply(fit$allocation[it, ], st$unit_of_sample, function(x) x[1])
    as.integer(unit_group[unit])
  }, integer(length(unit)))
  matrix(out, nrow = length(unit))
}
