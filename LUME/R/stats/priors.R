# Log prior distributions over the discrete structures (up to additive constants).

# Poisson prior on the parent-set cardinality, zero mass above the fan-in F.
LogParentSetPrior <- function(n_parents, lambda, max_parents) {
  if (n_parents > max_parents) return(-Inf)
  LogPoissonMass(n_parents, lambda)
}

# Geometric prior on the distances between changepoints with tau_0 = 1 and tau_H = T + 1
# The product telescopes to |tau| log(rho) + (T - |tau|) log(1 - rho).
LogChangepointPrior <- function(n_changepoints, n_time, rho, max_changepoints) {
  if (n_changepoints > max_changepoints) return(-Inf)
  n_changepoints * log(rho) + (n_time - n_changepoints) * log1p(-rho)
}

# Prior on the number of groups and the allocation vector:
# G ~ Poisson(lambda_G) truncated to G >= 1, and p(v | G) = C(N-1, G-1)^{-1} prod_g n_g! / N!.
LogGroupAllocationPrior <- function(group_sizes, lambda_groups) {
  G <- length(group_sizes)
  N <- sum(group_sizes)
  G * log(lambda_groups) - lgamma(G + 1) -
    lchoose(N - 1, G - 1) + sum(lgamma(group_sizes + 1)) - lgamma(N + 1)
}
