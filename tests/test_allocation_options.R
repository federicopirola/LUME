# Allocation move (LUME_GH / LUME_GH_static), default and optional settings: exact posterior over the 15 partitions of
# 4 samples, one variable regressed on its own previous value, delta2 fixed.
section("Allocation move vs exact posterior")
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

d2 <- 1
set.seed(806)
N <- 4L; n_time <- 4L; lambda <- 1
slope <- c(0.8, 0.8, -0.6, -0.6)
D <- array(0, c(N, n_time + 1L, 1)); D[, 1, 1] <- rnorm(N)
for (t in 1:n_time) D[, t + 1L, 1] <- slope * D[, t, 1] + rnorm(N)
x <- D[, 1:n_time, 1]; yy <- D[, 2:(n_time + 1L), 1]
us <- UnitSufficientStats(D, "subject")
Parts <- function(n) { out <- list(1L); for (i in seq_len(n - 1)) out <- unlist(lapply(out, function(v)
  lapply(seq_len(max(v) + 1L), function(g) c(v, g))), recursive = FALSE); out }
parts <- Parts(N)
Xa <- cbind(1, as.vector(x)); ya <- as.vector(yy); who <- rep(seq_len(N), n_time)
ex <- Normalise(vapply(parts, function(v) CoupledLogEvidence(Xa, ya, v[who], d2) +
                         LogGroupAllocationPrior(tabulate(v), lambda), numeric(1)))
Together <- function(p) { pr <- combn(N, 2); apply(pr, 2, function(ij) sum(p[vapply(parts, function(v) v[ij[1]] == v[ij[2]], logical(1))])) }
ctx <- CoupledCtx(2, lambda_groups = lambda)
base <- vapply(parts, function(v) CoupledLogEvidence(Xa, ya, v[who], d2) + LogGroupAllocationPrior(tabulate(v), lambda), numeric(1))
settings <- list(list(), list(uniform_sample_selection = TRUE), list(labelled_allocation_prior = FALSE),
                 list(uniform_sample_selection = TRUE, labelled_allocation_prior = FALSE))
for (setting in settings) {
  labelled <- !isFALSE(setting$labelled_allocation_prior)
  ex <- Normalise(base + if (labelled) lgamma(vapply(parts, max, numeric(1)) + 1) else 0)
  ctx <- do.call(CoupledCtx, c(list(p = 2, lambda_groups = lambda), setting))
  set.seed(807)
  v <- seq_len(N)
  states <- list(list(parents = 1L, mu = numeric(2), sigma2 = 1, delta2 = d2, beta = matrix(0, N, 2)))
  cnt <- numeric(length(parts)); key <- vapply(parts, paste, "", collapse = ",")
  for (it in 1:80000) {
    u <- UpdateGroupAllocation(v, us, states, ctx); v <- u$v; states <- u$states
    states[[1]] <- DrawMuSigma(states[[1]], u$agg, ctx)
    canon <- match(v, unique(v))
    if (it > 1000) { j <- match(paste(canon, collapse = ","), key); cnt[j] <- cnt[j] + 1 }
  }
  expect_close(Together(cnt / sum(cnt)), Together(ex), 0.012,
               paste("co-allocation probabilities match the exact posterior, uniform_sample_selection =",
                     isTRUE(setting$uniform_sample_selection), "labelled_allocation_prior =", labelled))
}
