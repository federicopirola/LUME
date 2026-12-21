# Collapsed (marginal) likelihood of one outcome regression with segment-/group-specific
# coefficients  beta_h ~ N(mu, sigma2 * delta2 * I),  sigma2 ~ IG(a, b),  beta_h and sigma2 integrated out.
#
# With  A_h = I + delta2 * X_h'X_h,  r_h = X_h'(y_h - X_h mu),  the log marginal likelihood is
#   lgamma(n/2 + a) - lgamma(a) - n/2 log(pi) + a log(2b) - D/2 - (n/2 + a) log(2b + E)
#   D = sum_h log det A_h ,  E = sum_h [ |y_h - X_h mu|^2 - delta2 r_h' A_h^{-1} r_h ],  n = sum_h n_h.
# All quantities are computed from the sufficient statistics of the design columns `idx`.

# Per-segment (log det A_h, E_h) for a single segment given its cross-products.
SegmentMarginalTerms <- function(S, b, yy, mu, delta2) {
  A <- delta2 * S
  diag(A) <- diag(A) + 1
  R <- chol(A)
  Smu <- S %*% mu
  r <- b - Smu
  rss <- yy - 2 * sum(mu * b) + sum(mu * Smu)
  q <- forwardsolve(t(R), r)
  c(logdet = 2 * sum(log(diag(R))), quad = max(rss - delta2 * sum(q^2), 0))
}

# (log det, quad) for every segment of `agg`, as a 2 x H matrix.
MarginalTerms <- function(agg, outcome, idx, mu, delta2) {
  vapply(seq_len(agg$H), function(h) {
    SegmentMarginalTerms(S = SegmentGram(agg, idx, h), b = agg$ZY[idx, outcome, h],
                         yy = agg$YY[outcome, h], mu = mu, delta2 = delta2)
  }, numeric(2))
}

LogMarginalFromTerms <- function(n, logdet, quad, a, b) {
  lgamma(n / 2 + a) - lgamma(a) - n / 2 * log(pi) + a * log(2 * b) -
    logdet / 2 - (n / 2 + a) * log(2 * b + quad)
}

LogMarginalLikelihood <- function(agg, outcome, idx, mu, delta2, a, b) {
  tt <- MarginalTerms(agg, outcome, idx, mu, delta2)
  LogMarginalFromTerms(sum(agg$n), sum(tt[1, ]), sum(tt[2, ]), a, b)
}

# Likelihood with the coefficients integrated out but CONDITIONAL on sigma2:
#   y_h | mu, sigma2, delta2 ~ N(X_h mu, sigma2 (I + delta2 X_h X_h'))
# Used by the structure moves of the globally coupled models, whose proposal of mu depends on sigma2.
LogLikelihoodFromTerms <- function(n, logdet, quad, sigma2) {
  -n / 2 * log(2 * pi * sigma2) - logdet / 2 - quad / (2 * sigma2)
}

LogLikelihoodGivenSigma <- function(agg, outcome, idx, mu, sigma2, delta2) {
  tt <- MarginalTerms(agg, outcome, idx, mu, delta2)
  LogLikelihoodFromTerms(sum(agg$n), sum(tt[1, ]), sum(tt[2, ]), sigma2)
}
