# Log-densities and samplers used throughout LUME. Everything is on the log scale.

SampleInverseGamma <- function(shape, rate) {
  1 / rgamma(1, shape = shape, rate = rate)
}

LogInverseGammaDensity <- function(x, shape, rate) {
  shape * log(rate) - lgamma(shape) - (shape + 1) * log(x) - rate / x
}

LogPoissonMass <- function(x, lambda) {
  x * log(lambda) - lambda - lgamma(x + 1)
}

# Draw from N(P^{-1} h, scale * P^{-1}) given the precision matrix P and the linear term h.
SampleGaussianFromPrecision <- function(precision, linear, scale = 1) {
  m <- length(linear)
  R <- chol(precision)
  mean <- backsolve(R, forwardsolve(t(R), linear))
  mean + sqrt(scale) * backsolve(R, rnorm(m))
}

# log N(x; mean, scale * P^{-1}) for a precision matrix P.
LogGaussianDensityPrecision <- function(x, mean, precision, scale = 1) {
  m <- length(x)
  R <- chol(precision)
  z <- R %*% (x - mean)
  -0.5 * m * log(2 * pi * scale) + sum(log(diag(R))) - 0.5 * sum(z^2) / scale
}

LogGaussianDensityCovariance <- function(x, mean, covariance) {
  LogGaussianDensityPrecision(x, mean, chol2inv(chol(covariance)))
}

# N(mean, sd^2) truncated to [lower, upper], vectorised over mean/sd (lower/upper are scalars or vectors
# of the same length). Inversion method: draw u uniform on (Phi(a), Phi(b)) with a = (lower - mean)/sd,
# b = (upper - mean)/sd, return mean + sd * qnorm(u). When the interval lies many standard deviations
# from the mean (clinical bounds with a full conditional centred far outside them) Phi(b) - Phi(a)
# underflows; those draws use the same inversion on the log scale in the lower tail (mirroring an
# upper-tail interval), so the result is always inside [lower, upper]. Elsewhere the draw is unchanged.
RTruncNorm <- function(mean, sd, lower = -Inf, upper = Inf) {
  n <- max(length(mean), length(sd))
  mean <- rep_len(mean, n); sd <- rep_len(sd, n)
  a <- (lower - mean) / sd
  b <- (upper - mean) / sd
  U <- runif(n)
  pa <- pnorm(a); pb <- pnorm(b)
  u <- pa + U * (pb - pa)
  u <- pmin(pmax(u, .Machine$double.eps), 1 - .Machine$double.eps)
  x <- mean + sd * qnorm(u)
  tail <- which((pb - pa) < 1e-8)
  if (length(tail)) {
    a <- rep_len(a, n); b <- rep_len(b, n)
    flip <- a[tail] > 0
    lo <- ifelse(flip, -b[tail], a[tail]); hi <- ifelse(flip, -a[tail], b[tail])
    lpa <- pnorm(lo, log.p = TRUE); lpb <- pnorm(hi, log.p = TRUE)
    logu <- lpb + log(U[tail] + (1 - U[tail]) * exp(lpa - lpb))
    z <- pmin(pmax(qnorm(logu, log.p = TRUE), lo), hi)
    x[tail] <- mean[tail] + sd[tail] * ifelse(flip, -z, z)
  }
  pmin(pmax(x, lower), upper)
}
