# Ordinal variables as a partial latent representation of a continuous variable.
#
# Only the order of an ordinal variable's observations is informative. `ordinal` (given to LUME_DBN /
# LUME_NH / LUME_GH / LUME_GH_static) is a named list, one entry per ordinal column of `data`:
#   ordinal = list(pain_score = c("none", "mild", "moderate", "severe"))
# giving the levels from smallest to largest, exactly as they appear in that column (character,
# factor or already-integer-coded, matched via as.character). Every ordinal variable is treated
# internally as continuous (a latent Gaussian, as in the rest of the package); only its observation
# mechanism differs: an observed level constrains, but does not pin down, the latent value.

# Replace every ordinal column of `data` with its integer rank (1 = smallest level); NA stays NA.
# Returns the modified data.frame; `ordinal` itself (the level lists) is kept unchanged by the caller.
PrepareOrdinalColumns <- function(ordinal, data) {
  if (is.null(names(ordinal)) || any(names(ordinal) == "") || anyDuplicated(names(ordinal))) {
    stop("`ordinal` must be a named list with one distinct entry per ordinal variable.")
  }
  for (v in names(ordinal)) {
    if (!v %in% names(data)) stop("Ordinal variable '", v, "' is not a column of `data`.")
    levels_v <- as.character(ordinal[[v]])
    if (length(levels_v) < 2) stop("Ordinal variable '", v, "' needs at least two levels.")
    if (anyDuplicated(levels_v)) stop("Ordinal variable '", v, "' has duplicate levels: ", paste(levels_v, collapse = ", "))
    x <- as.character(data[[v]])
    rank <- match(x, levels_v)
    bad <- !is.na(x) & is.na(rank)
    if (any(bad)) stop("Ordinal variable '", v, "' has value(s) not among its levels (", paste(levels_v, collapse = ", "),
                       "): ", paste(unique(x[bad]), collapse = ", "))
    data[[v]] <- rank
  }
  data
}

# Called once, right after the rank-coded data has been turned into the [sample, time, variable] array D
# (before InitialImputation, so that NA still marks truly missing entries): reads off the fixed observed
# rank of every entry of each ordinal variable, then replaces the observed entries of D with an initial
# latent value consistent with the order and roughly on a standard-normal scale (a van der Waerden /
# normal-scores transform: the level's mid-empirical-CDF mapped through the standard normal quantile
# function), leaving genuinely missing entries as NA for the usual initial imputation to fill in.
# Returns list(D = <updated array>, info = NULL | named list, one entry per ordinal variable, of
# list(index, levels, n_levels, rank = <N x (T+1) integer matrix, NA where missing>)).
InitializeOrdinalLatents <- function(D, ordinal, variables) {
  if (is.null(ordinal)) return(list(D = D, info = NULL))
  info <- list()
  for (v in names(ordinal)) {
    i <- match(v, variables)
    rank <- D[, , i]
    obs <- !is.na(rank)
    L <- length(ordinal[[v]])
    n <- sum(obs)
    if (n == 0) stop("Ordinal variable '", v, "' has no observed value.")
    counts <- tabulate(rank[obs], nbins = L)
    if (any(counts == 0)) warning("Ordinal variable '", v, "' has no observations for level(s): ",
                                  paste(ordinal[[v]][counts == 0], collapse = ", "))
    cum <- cumsum(counts)
    score <- qnorm((c(0, cum[-L]) + cum) / (2 * n))
    D[, , i][obs] <- score[rank[obs]]
    info[[v]] <- list(index = i, levels = ordinal[[v]], n_levels = L, rank = rank)
  }
  list(D = D, info = info)
}
