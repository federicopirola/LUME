# Conversion between the long data.frame format (Sample_Id, Time, X_1, ..., X_k) and the
# [sample, time, variable] array used by the samplers, plus standardisation and MCAR missingness.

LongToDataArray <- function(df, sample_id = "Sample_Id", time_id = "Time",
                            variables = setdiff(names(df), c(sample_id, time_id))) {
  samples <- sort(unique(df[[sample_id]]))
  times <- sort(unique(df[[time_id]]))
  if (length(times) < 2) stop("At least two time points are required.")
  if (any(diff(times) != 1)) stop("Time points must be equally spaced integers (0, 1, ..., T).")
  D <- array(NA_real_, dim = c(length(samples), length(times), length(variables)),
             dimnames = list(as.character(samples), as.character(times), variables))
  s_idx <- match(df[[sample_id]], samples)
  t_idx <- match(df[[time_id]], times)
  for (v in seq_along(variables)) {
    D[cbind(s_idx, t_idx, v)] <- as.numeric(df[[variables[v]]])
  }
  list(D = D, variables = variables, samples = samples, times = times)
}

DataArrayToLong <- function(D, sample_id = "Sample_Id", time_id = "Time",
                            samples = as.numeric(dimnames(D)[[1]]),
                            times = as.numeric(dimnames(D)[[2]])) {
  N <- dim(D)[1]; T1 <- dim(D)[2]
  out <- data.frame(rep(samples, times = T1), rep(times, each = N))
  names(out) <- c(sample_id, time_id)
  vals <- as.data.frame(matrix(D, nrow = N * T1, ncol = dim(D)[3]))
  names(vals) <- dimnames(D)[[3]]
  cbind(out, vals)
}

# Standardizes every variable except `exclude` (ordinal columns, standardized separately and repeatedly by
# StandardizeOrdinalColumns) to mean 0 / variance 1. Returns the mean/sd actually used (NA at excluded
# positions) alongside the standardized array, so callers can map values back to their original scale.
StandardizeDataArray <- function(D, exclude = integer(0)) {
  k <- dim(D)[3]
  m <- rep(NA_real_, k); s <- rep(NA_real_, k)
  for (v in setdiff(seq_len(k), exclude)) {
    x <- D[, , v]
    m[v] <- mean(x, na.rm = TRUE); s[v] <- sd(x, na.rm = TRUE)
    D[, , v] <- (x - m[v]) / s[v]
  }
  list(D = D, mean = m, sd = s)
}

# Missing completely at random (Bernoulli) mask over the variable entries of a long data.frame.
ApplyMCARMissingness <- function(df, rate, sample_id = "Sample_Id", time_id = "Time",
                                 variables = setdiff(names(df), c(sample_id, time_id))) {
  for (v in variables) df[[v]][runif(nrow(df)) < rate] <- NA
  df
}
