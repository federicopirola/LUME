# Gibbs update of the regression parameters of one outcome:
#   sigma2 | y, mu, delta2      collapsed step, coefficients integrated out
#   beta_h | y, sigma2, delta2   one draw per segment / group
#   delta2 | beta, sigma2, mu
# The global mean vector mu is not updated here; it is refreshed jointly with the parent set
# (UpdateParentSet), the changepoint set (UpdateChangepoints) or the allocation vector (GH).
# `ctx$alpha_delta`/`ctx$beta_delta` are length-k vectors (one entry per outcome; see
# R/models/lume_engine.R's ResolveDeltaPrior()), indexed here by `outcome`.
UpdateParameters <- function(state, outcome, agg, ctx) {
  idx <- c(1L, state$parents + 1L)
  mu <- state$mu[idx]
  state$sigma2 <- SampleSigma2(agg, outcome, idx, mu, state$delta2, ctx$a_sigma, ctx$b_sigma)
  betas <- SampleBetas(agg, outcome, idx, mu, state$sigma2, state$delta2)
  state$delta2 <- SampleDelta2(betas, mu, state$sigma2, ctx$alpha_delta[outcome], ctx$beta_delta[outcome])
  state$beta <- matrix(0, agg$H, ctx$p)
  state$beta[, idx] <- betas
  state
}
