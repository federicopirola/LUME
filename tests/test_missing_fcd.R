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

t0_prior <- c(0.7, 2)
joint <- function(x, i, s, t, segment_of, prior_mean, prior_var) {
  D2 <- D; D2[s, t + 1, i] <- x
  if (t == 0 && !is.finite(prior_var)) { prior_mean <- t0_prior[1]; prior_var <- t0_prior[2] }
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
  mean_num <- x0 + ((f(x0 + h) - f(x0 - h)) / (2 * h)) / prec
  fc <- MissingFullConditional(D, i, s, t, states, children[[i]], models[[mname]], 0.3, pv, t0_prior = t0_prior)
  worst <- max(worst, abs(fc$mean - mean_num), abs(fc$var - 1 / prec))
}
expect_true(worst < 1e-5, sprintf("mean and variance agree for all (variable, time) incl. boundaries, NH and GH segmentation (max err %.2g)", worst))

section("Vectorised imputation sweep keeps observed values and fills all missing entries")
miss <- array(FALSE, dim(D)); miss[cbind(c(1, 2, 3, 4), c(1, 3, 4, 7), c(1, 2, 3, 1))] <- TRUE
D2 <- ImputeMissingValues(D, miss, states, models$NH, 0, 1)
expect_true(all(D2[!miss] == D[!miss]) && all(D2[miss] != D[miss]), "only the flagged entries change")

section("Flat prior: every t = 0 cell takes the observed mean and variance of its variable as prior")
set.seed(91)
Df <- array(rnorm(1 * 6 * 2, mean = 10, sd = 2), c(1, 6, 2)); Df[1, 1, ] <- NA
m <- ObservedMoments(Df)
expect_close(m[1, ], c(mean(Df[1, -1, 1]), var(Df[1, -1, 1])), 1e-12, "mean and variance of the observed values")
expect_close(ObservedMoments(Df, exclude = 2L)[2, ], c(0, 1), 1e-12, "excluded (ordinal) variables keep (0, 1)")
Df0 <- Df; Df0[1, 1, ] <- 10
no_parents <- list(list(parents = integer(0), beta = matrix(c(10, 0, 0), 1), sigma2 = 1),
                   list(parents = integer(0), beta = matrix(c(10, 0, 0), 1), sigma2 = 1))
one_segment <- function(j, s, t) rep(1L, length(s))
fc <- MissingFullConditional(Df0, 1, 1, 0, no_parents, integer(0), one_segment, 0, Inf, t0_prior = m[1, ])
expect_close(c(fc$mean, fc$var), unname(m[1, ]), 1e-12, "without children the full conditional is the observed distribution")
child <- no_parents; child[[2]] <- list(parents = 1L, beta = matrix(c(1, 0.5, 0), 1), sigma2 = 1)
a <- MissingFullConditional(Df0, 1, 1, 0, child, 2L, one_segment, 0, Inf, t0_prior = m[1, ])
prec <- 1 / m[1, "var"] + 0.5^2
expect_close(c(a$mean, a$var), unname(c((m[1, "mean"] / m[1, "var"] + 0.5 * (Df0[1, 2, 2] - 1)) / prec, 1 / prec)), 1e-12,
             "with a child the observed-moments prior is combined with the child's likelihood")
later <- lapply(list(c(0, 1), c(50, 9)), function(pr) MissingFullConditional(Df0, 1, 1, 2, child, 2L, one_segment, 0, Inf, t0_prior = pr))
expect_close(c(later[[1]]$mean, later[[1]]$var), c(later[[2]]$mean, later[[2]]$var), 1e-12, "t >= 1 keeps the flat prior")
gauss <- lapply(list(c(0, 1), c(50, 9)), function(pr) MissingFullConditional(Df0, 1, 1, 0, child, 2L, one_segment, 0, 10, t0_prior = pr))
expect_close(c(gauss[[1]]$mean, gauss[[1]]$var), c(gauss[[2]]$mean, gauss[[2]]$var), 1e-12, "a finite prior variance applies at t = 0 too")

single <- data.frame(Sample_Id = 1, Time = 0:40, X_1 = rnorm(41, 10, 2), X_2 = rnorm(41, -5, 1))
single[1, c("X_1", "X_2")] <- NA
fit_flat <- LUME_DBN(single, missing_prior_var = Inf, max_parents = 0, epochs = 4000, verbose_every = 0)
draws <- fit_flat$missing$samples
observed <- colMeans(single[-1, c("X_1", "X_2")])
expect_true(all(abs(colMeans(draws) - observed) < 0.4) && all(abs(apply(draws, 2, sd) / apply(single[-1, c("X_1", "X_2")], 2, sd) - 1) < 0.2),
            "single time series, no parent sets: t = 0 values follow the observed mean and sd of their variable")
expect_close(unname(fit_flat$settings$missing_t0_prior[1, ]), c(mean(single$X_1[-1]), var(single$X_1[-1])), 1e-12,
             "the observed moments are saved with the fit")
