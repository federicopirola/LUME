section("Missing-value full conditional vs numerical derivatives of the joint log density")
set.seed(4)
k <- 3; N <- 5; n_time <- 6; p <- k + 1
D <- array(rnorm(N * (n_time + 1) * k), c(N, n_time + 1, k))
mk_state <- function(parents, H) list(parents = parents, sigma2 = runif(1, 0.5, 2),
  beta = { b <- matrix(0, H, p); b[, c(1, parents + 1)] <- rnorm(H * (length(parents) + 1)); b })
states <- list(mk_state(c(2L, 3L), 2), mk_state(c(1L), 2), mk_state(c(1L, 2L), 2))
cps <- list(c(3L), c(5L), integer(0)); states[[3]]$beta <- states[[3]]$beta[1, , drop = FALSE]
v <- c(1, 2, 1, 2, 2)
models <- list(
  NH = function(j, s, t) SegmentIndexFromChangepoints(cps[[j]], n_time)[t],
  GH = function(j, s, t) rep(0L, length(s)))
models$GH <- function(j, s, t) pmin(v[s], nrow(states[[j]]$beta))
children <- lapply(1:k, function(i) which(vapply(states, function(st) i %in% st$parents, logical(1))))

joint <- function(x, i, s, t, segment_of, prior_mean, prior_var) {
  D2 <- D; D2[s, t + 1, i] <- x
  lp <- if (is.finite(prior_var)) dnorm(x, prior_mean, sqrt(prior_var), log = TRUE) else 0
  for (tau in intersect(c(t, t + 1), 1:n_time)) for (j in 1:k) {
    z <- c(1, D2[s, tau, ]); h <- segment_of(j, s, tau)
    lp <- lp + dnorm(D2[s, tau + 1, j], sum(states[[j]]$beta[h, ] * z), sqrt(states[[j]]$sigma2), log = TRUE)
  }
  lp
}
worst <- 0
for (mname in names(models)) for (pv in c(1, 4, Inf)) for (t in 0:n_time) for (i in 1:k) {
  s <- 2; x0 <- D[s, t + 1, i]; h <- 1e-2
  f <- function(x) joint(x, i, s, t, models[[mname]], 0.3, pv)
  prec <- -(f(x0 + h) - 2 * f(x0) + f(x0 - h)) / h^2
  if (prec < 1e-6) next  # improper (flat prior and no information): handled by fallback
  mean_num <- x0 + ((f(x0 + h) - f(x0 - h)) / (2 * h)) / prec
  fc <- MissingFullConditional(D, i, s, t, states, children[[i]], models[[mname]], 0.3, pv)
  worst <- max(worst, abs(fc$mean - mean_num), abs(fc$var - 1 / prec))
}
expect_true(worst < 1e-5, sprintf("mean and variance agree for all (variable, time) incl. boundaries, NH and GH segmentation (max err %.2g)", worst))

section("Vectorised imputation sweep keeps observed values and fills all missing entries")
miss <- array(FALSE, dim(D)); miss[cbind(c(1, 2, 3, 4), c(1, 3, 4, 7), c(1, 2, 3, 1))] <- TRUE
D2 <- ImputeMissingValues(D, miss, states, models$NH, 0, 1)
expect_true(all(D2[!miss] == D[!miss]) && all(D2[miss] != D[miss]), "only the flagged entries change")
