# Globally coupled coefficients: the structure moves must leave the exact posterior invariant. delta2 is fixed,
# so that p(y | structure) is a one-dimensional integral over sigma2 (beta_h and mu integrate out analytically):
#   y | sigma2 ~ N(0, sigma2 (I + delta2 B) + v0 X X'),   B = X X' restricted to pairs of rows in the same segment.
section("Globally coupled models: parent-set and changepoint moves vs exact posteriors")

CoupledLogEvidence <- function(X, y, segment, delta2, a = 0.01, b = 0.01, v0 = 1) {
  n <- length(y)
  V <- diag(n) + delta2 * outer(segment, segment, "==") * tcrossprod(X)
  R <- chol(V)
  u <- backsolve(R, y, transpose = TRUE)
  s <- svd(backsolve(R, X, transpose = TRUE))
  z <- as.numeric(crossprod(s$u, u))
  d <- s$d^2 * v0
  rest <- max(sum(u^2) - sum(z^2), 0)
  l <- seq(-6, 6, length.out = 601)
  logdet <- 2 * sum(log(diag(R)))
  v <- vapply(l, function(g) {
    s2 <- exp(g)
    -0.5 * (n * log(2 * pi) + logdet + (n - length(z)) * g + sum(log(s2 + d)) + rest / s2 + sum(z^2 / (s2 + d))) +
      a * log(b) - lgamma(a) - (a + 1) * g - b / s2 + g
  }, numeric(1))
  max(v) + log(sum(exp(v - max(v))) * (l[2] - l[1]))
}
Normalise <- function(lw) { w <- exp(lw - max(lw)); w / sum(w) }
CoupledCtx <- function(p, ...) {
  c(list(p = p, a_sigma = 0.01, b_sigma = 0.01, coupling = TRUE, mu_prior_mean = rep(0, p), mu_prior_cov = diag(1, p)), list(...))
}
DrawMuSigma <- function(st, agg, ctx, gibbs_mu = TRUE, outcome = 1) {
  idx <- c(1L, st$parents + 1L)
  if (gibbs_mu) st$mu[idx] <- SampleMu(MuPosterior(agg, outcome, idx, st$sigma2, st$delta2, ctx$mu_prior_mean, ctx$mu_prior_cov))
  st$sigma2 <- SampleSigma2(agg, outcome, idx, st$mu[idx], st$delta2, ctx$a_sigma, ctx$b_sigma)
  st
}

# The Bayes identity used in the acceptance ratio: marginal likelihood x posterior of sigma2 = conditional
# likelihood x prior of sigma2.
set.seed(801)
X <- cbind(1, matrix(rnorm(3 * 20), 20)); y <- rnorm(20)
D <- array(0, c(20, 2, 3)); D[, 1, ] <- X[, -1]; D[, 2, 1] <- y
agg1 <- AggregateStats(UnitSufficientStats(D, "time"), 1L)
mu <- c(0.2, -0.1, 0.3); s2 <- 1.7; d2 <- 0.8
idx <- 1:3
quad <- MarginalTerms(agg1, 1, idx, mu, d2)[2, 1]
lhs <- LogMarginalLikelihood(agg1, 1, idx, mu, d2, 0.01, 0.01) + LogInverseGammaDensity(s2, 0.01 + 10, 0.01 + quad / 2)
rhs <- LogLikelihoodGivenSigma(agg1, 1, idx, mu, s2, d2) + LogInverseGammaDensity(s2, 0.01, 0.01)
expect_close(lhs, rhs, 1e-8, "marginal likelihood x p(sigma2 | y) = likelihood given sigma2 x p(sigma2)")

# 1. Parent sets: 3 candidates, 2 fixed segments, 20 observations (small, so that sigma2 is uncertain).
set.seed(1)
n <- 10; d2 <- 1
X <- cbind(1, matrix(rnorm(3 * n), n)); seg <- rep(1:2, each = n / 2)
w <- c(0.3, 0.5, 0.25, 0)
beta <- sapply(1:2, function(h) w + rnorm(4, 0, 0.2) * (w != 0))
y <- rowSums(X * t(beta)[seg, ]) + rnorm(n)
D <- array(0, c(1, n + 1, 4)); D[1, 1:n, 1:3] <- X[, -1]; D[1, 2:(n + 1), 4] <- y
us <- UnitSufficientStats(D, "time")
agg <- AggregateStats(us, seg)
sets <- list(integer(0), 1L, 2L, 3L, 1:2, c(1L, 3L), 2:3, 1:3)
ex <- Normalise(vapply(sets, function(s) CoupledLogEvidence(X[, c(1, s + 1), drop = FALSE], y, seg, d2), numeric(1)))
Edges <- function(p) vapply(1:3, function(j) sum(p[vapply(sets, function(s) j %in% s, logical(1))]), numeric(1))
ctx <- CoupledCtx(5, edge_status = rep(list(list(uncertain = 1:3, fixed = integer(0))), 4), max_parents = 3, lambda_parents = 1,
                  structure_prior = "poisson")
# the exact posterior includes the same structure prior as the move
logprior <- vapply(sets, function(s) LogStructurePrior(s, 4, ctx), numeric(1))
ex <- Normalise(log(ex) + logprior)
for (gibbs in c(TRUE, FALSE)) {
  set.seed(803)
  st <- list(parents = integer(0), mu = numeric(5), sigma2 = 1, delta2 = d2)
  cnt <- numeric(8); key <- vapply(sets, paste, "", collapse = ",")
  for (it in 1:150000) {
    st <- UpdateParentSet(st, 4, agg, ctx)
    st <- DrawMuSigma(st, agg, ctx, gibbs, outcome = 4)
    if (it > 1000) { j <- match(paste(st$parents, collapse = ","), key); cnt[j] <- cnt[j] + 1 }
  }
  expect_close(Edges(cnt / sum(cnt)), Edges(ex), 0.009,
               paste("parent-set move: edge probabilities match the exact posterior,", if (gibbs) "with" else "without", "the extra mu step"))
}

# 2. Changepoint sets: 8 time points, at most 2 changepoints, parent set fixed, 3 replicates per time point.
set.seed(804)
n_time <- 8L; N <- 3L; rho <- 0.2
x <- matrix(rnorm(N * n_time), N)
slope <- ifelse(seq_len(n_time) < 5, 0.1, 0.8)
yy <- x * rep(slope, each = N) + rnorm(N * n_time)
D <- array(0, c(N, n_time + 1L, 2)); D[, 1:n_time, 2] <- x; D[, 2:(n_time + 1L), 1] <- yy
us <- UnitSufficientStats(D, "time")
cps <- c(list(integer(0)), as.list(2:n_time), combn(2:n_time, 2, simplify = FALSE))
Xc <- cbind(1, as.vector(x)); yc <- as.vector(yy); time <- rep(seq_len(n_time), each = N)
ex <- Normalise(vapply(cps, function(tau) {
  CoupledLogEvidence(Xc, yc, SegmentIndexFromChangepoints(tau, n_time)[time], d2) +
    LogChangepointPrior(length(tau), n_time, rho, 2)
}, numeric(1)))
Position <- function(p) vapply(2:n_time, function(t) sum(p[vapply(cps, function(s) t %in% s, logical(1))]), numeric(1))
ctx <- CoupledCtx(3, n_time = n_time, max_changepoints = 2, rho = rho)
set.seed(805)
st <- list(parents = 2L, mu = numeric(3), sigma2 = 1, delta2 = d2, changepoints = integer(0))
a <- AggregateStats(us, rep(1L, n_time))
cnt <- numeric(length(cps)); key <- vapply(cps, paste, "", collapse = ",")
for (it in 1:80000) {
  u <- UpdateChangepoints(st, 1, a, us, ctx); st <- u$state; a <- u$agg
  st <- DrawMuSigma(st, a, ctx)
  if (it > 1000) { j <- match(paste(st$changepoints, collapse = ","), key); cnt[j] <- cnt[j] + 1 }
}
expect_close(Position(cnt / sum(cnt)), Position(ex), 0.012, "changepoint move: position probabilities match the exact posterior")
