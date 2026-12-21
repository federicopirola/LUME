# Initial completion of the data array before the first MCMC iteration:
# a missing value is set to the mean of its variable at the same time point when at least
# `min_obs` observations are available there, otherwise to the overall mean of the variable.
InitialImputation <- function(D, min_obs = 5) {
  for (v in seq_len(dim(D)[3])) {
    overall <- mean(D[, , v], na.rm = TRUE)
    if (is.nan(overall)) stop("Variable ", dimnames(D)[[3]][v], " has no observed value.")
    for (t in seq_len(dim(D)[2])) {
      x <- D[, t, v]
      obs <- !is.na(x)
      if (all(obs)) next
      D[!obs, t, v] <- if (sum(obs) >= min_obs) mean(x[obs]) else overall
    }
  }
  D
}
