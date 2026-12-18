# Convergence diagnostics on the edge indicators of Q independent chains.

# Potential scale reduction factor of every edge X_j -> X_i (i != j) at the iterations
# `every, 2 * every, ...`:
#   W = mean_q s2_q ,  B / e = var_q(mean_q) ,  PSRF = sqrt(((1 - 1/e) W + B/e) / W).
# An edge that never changes and agrees across chains has PSRF = 1; an edge that is constant within
# every chain but differs between chains has PSRF = Inf.
# Returns a data.frame(iteration, rate) with rate = Phi_alpha(e), the share of edges with PSRF <= threshold.
ComputePSRF <- function(chains, every = 100, threshold = 1.1) {
  arrays <- lapply(chains, function(f) EdgeSampleArray(f))
  k <- dim(arrays[[1]])[1]
  E <- dim(arrays[[1]])[3]
  Q <- length(arrays)
  if (Q < 2) stop("At least two chains are required.")
  off <- which(row(diag(k)) != col(diag(k)))
  x <- lapply(arrays, function(a) matrix(a, nrow = k * k, ncol = E)[off, , drop = FALSE])
  cum1 <- lapply(x, function(m) t(apply(m, 1, cumsum)))
  cum2 <- lapply(x, function(m) t(apply(m^2, 1, cumsum)))
  its <- seq(every, E, by = every)
  rate <- vapply(its, function(e) {
    means <- vapply(cum1, function(cm) cm[, e] / e, numeric(nrow(x[[1]])))
    vars <- vapply(seq_len(Q), function(q) (cum2[[q]][, e] - e * means[, q]^2) / (e - 1), numeric(nrow(x[[1]])))
    W <- rowMeans(vars)
    Bn <- apply(means, 1, var)
    psrf <- ifelse(W > 1e-12, sqrt(((1 - 1 / e) * W + Bn) / W), ifelse(Bn < 1e-12, 1, Inf))
    mean(psrf <= threshold)
  }, numeric(1))
  data.frame(iteration = its, rate = rate)
}

# First iteration (multiple of `every`) after which every edge has PSRF <= threshold up to the end.
ConvergenceIteration <- function(psrf, tolerance = 1) {
  bad <- which(psrf$rate < tolerance)
  if (length(bad) == 0) return(psrf$iteration[1])
  if (max(bad) == nrow(psrf)) return(NA_integer_)
  psrf$iteration[max(bad) + 1L]
}

# Run Q independent chains of one of the LUME_* functions, optionally in parallel (forked processes).
RunChains <- function(model_fun, ..., n_chains = 5, cores = 1, seeds = seq_len(n_chains)) {
  run <- function(seed) { set.seed(seed); model_fun(...) }
  if (cores > 1) parallel::mclapply(seeds, run, mc.cores = cores) else lapply(seeds, run)
}
