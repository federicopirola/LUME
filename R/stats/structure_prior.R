# Prior over the parent set of an outcome, three options (`structure_prior`):
#   "poisson"         statistical prior: Poisson complexity penalty on the parent-set size + fan-in
#   "expert"          expert-informed prior from edge scores
#   "expert+poisson"  product of both: expert edge probabilities times the Poisson penalty on |pi|
#
# Expert prior: every candidate edge X_i(t-1) -> X_j(t) has a score s in [0, S] (S = `max_score`);
# p = s / S is its prior inclusion probability, edges are independent a priori:
#   p(pi_j) = prod_{i in pi_j} p_ji  prod_{i not in pi_j} (1 - p_ji).
# p = 0: forbidden edge, p = 1: mandatory edge, 0 < p < 1: uncertain edge (the only ones the sampler modifies).
# Fan-in: `max_parents` is a hard limit on the parent-set size in "poisson" mode only. In the expert modes the
# restriction is expressed by the scores (forbidden / mandatory edges), so max_parents is set to Inf.

UsesExpertScores <- function(ctx) ctx$structure_prior %in% c("expert", "expert+poisson")

# Validates the structure-prior settings in `ctx` and adds edge_prob (k x k, rows = children, columns = parents)
# and edge_status (per outcome: fixed / uncertain / forbidden candidate parents).
PrepareStructurePrior <- function(ctx, variables) {
  k <- length(variables)
  ctx$edge_prob <- NULL
  if (UsesExpertScores(ctx)) {
    S <- ctx$edge_scores
    if (is.null(S)) stop("`edge_scores` is required when structure_prior = \"expert\".")
    if (!is.matrix(S) || !is.numeric(S) || any(dim(S) != k)) stop("`edge_scores` must be a numeric ", k, " x ", k, " matrix (rows = children, columns = parents).")
    if (!is.null(rownames(S)) || !is.null(colnames(S))) {
      if (!all(variables %in% rownames(S)) || !all(variables %in% colnames(S)))
        stop("Row and column names of `edge_scores` must contain all variable names: ", paste(variables, collapse = ", "))
      S <- S[variables, variables]
    }
    if (!(ctx$max_score > 0)) stop("`max_score` must be positive.")
    used <- if (ctx$self_loop) matrix(TRUE, k, k) else row(S) != col(S)
    if (anyNA(S[used]) || any(S[used] < 0 | S[used] > ctx$max_score))
      stop("Edge scores must lie in [0, max_score] = [0, ", ctx$max_score, "].")
    S[!used] <- 0
    ctx$edge_prob <- S / ctx$max_score
  } else if (!is.null(ctx$edge_scores)) {
    warning("`edge_scores` is ignored because structure_prior = \"poisson\".")
  }
  ctx$edge_status <- lapply(seq_len(k), function(i) {
    cand <- CandidateParents(i, c(ctx, list(k = k)))
    if (!UsesExpertScores(ctx)) return(list(fixed = integer(0), uncertain = cand, forbidden = integer(0)))
    p <- ctx$edge_prob[i, cand]
    list(fixed = cand[p == 1], uncertain = cand[p > 0 & p < 1], forbidden = cand[p == 0])
  })
  n_fixed <- vapply(ctx$edge_status, function(s) length(s$fixed), integer(1))
  if (any(n_fixed > ctx$max_parents))
    stop("Outcome(s) ", paste(variables[n_fixed > ctx$max_parents], collapse = ", "), " have more mandatory edges than max_parents = ", ctx$max_parents, ".")
  ctx
}

# Log prior of the parent set of `outcome` (up to a constant): -Inf above the fan-in, otherwise the
# Poisson prior, the expert prior, or their product.
LogStructurePrior <- function(parents, outcome, ctx) {
  if (length(parents) > ctx$max_parents) return(-Inf)
  poisson <- if (ctx$structure_prior == "expert") 0 else LogPoissonMass(length(parents), ctx$lambda_parents)
  if (UsesExpertScores(ctx)) {
    cand <- CandidateParents(outcome, ctx)
    p <- ctx$edge_prob[outcome, cand]
    included <- cand %in% parents
    return(sum(log(p[included])) + sum(log1p(-p[!included])) + poisson)
  }
  poisson
}
