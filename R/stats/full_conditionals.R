# Full conditional distributions of the regression parameters of one outcome.
# `agg` holds the segment/group cross-products, `idx` the design columns of the current parent
# set (intercept first), `mu` the prior mean of the coefficients restricted to `idx`.

# sigma2 | y, mu, delta2 with the coefficients integrated out (collapsed Gibbs step).
SampleSigma2 <- function(agg, outcome, idx, mu, delta2, a, b) {
  tt <- MarginalTerms(agg, outcome, idx, mu, delta2)
  SampleInverseGamma(shape = a + sum(agg$n) / 2, rate = b + sum(tt[2, ]) / 2)
}

# beta_h | y, sigma2, delta2, mu for every segment/group; returns an H x length(idx) matrix.
SampleBetas <- function(agg, outcome, idx, mu, sigma2, delta2) {
  m <- length(idx)
  out <- matrix(0, nrow = agg$H, ncol = m)
  for (h in seq_len(agg$H)) {
    precision <- SegmentGram(agg, idx, h)
    diag(precision) <- diag(precision) + 1 / delta2
    out[h, ] <- SampleGaussianFromPrecision(precision, agg$ZY[idx, outcome, h] + mu / delta2, scale = sigma2)
  }
  out
}

# delta2 | beta, sigma2, mu  (beta: H x m matrix).
SampleDelta2 <- function(betas, mu, sigma2, alpha_delta, beta_delta) {
  ss <- sum(sweep(betas, 2, mu)^2)
  SampleInverseGamma(shape = alpha_delta + length(betas) / 2, rate = beta_delta + 0.5 * ss / sigma2)
}

# Posterior of the shared mean vector mu with all beta_h integrated out:
# N(mu_post, Precision^{-1}) where Precision = Sigma0^{-1} + sum_h X_h' (sigma2 (I + delta2 X_h X_h'))^{-1} X_h.
MuPosterior <- function(agg, outcome, idx, sigma2, delta2, prior_mean, prior_cov) {
  m <- length(idx)
  prior_precision <- solve(prior_cov[idx, idx, drop = FALSE])
  precision <- prior_precision
  linear <- as.numeric(prior_precision %*% prior_mean[idx])
  for (h in seq_len(agg$H)) {
    S <- SegmentGram(agg, idx, h)
    A <- delta2 * S
    diag(A) <- diag(A) + 1
    Ainv <- chol2inv(chol(A))
    SAinv <- S %*% Ainv
    precision <- precision + (SAinv + t(SAinv)) / (2 * sigma2)
    linear <- linear + as.numeric(Ainv %*% agg$ZY[idx, outcome, h]) / sigma2
  }
  list(precision = precision, linear = linear)
}

SampleMu <- function(post) SampleGaussianFromPrecision(post$precision, post$linear)

LogMuPosteriorDensity <- function(mu, post) {
  LogGaussianDensityPrecision(mu, mean = solve(post$precision, post$linear), precision = post$precision)
}

LogMuPriorDensity <- function(mu, idx, prior_mean, prior_cov) {
  LogGaussianDensityCovariance(mu, prior_mean[idx], prior_cov[idx, idx, drop = FALSE])
}
