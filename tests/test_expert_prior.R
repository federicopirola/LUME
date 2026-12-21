section("Expert structure prior: prior, proposals, initial network, exact posterior")
set.seed(12)
key <- function(x) if (length(x) == 0) "none" else paste(sort(x), collapse = ",")

# --- prior is a normalised product of independent Bernoulli edge priors --------------------------------
k <- 4; S <- 5
scores <- matrix(c(0, 5, 2, 3,   1, 0, 0, 5,   4, 2, 0, 1,   5, 0, 3, 0), k, byrow = TRUE,
                 dimnames = list(paste0("V", 1:k), paste0("V", 1:k)))
ctx <- list(k = k, self_loop = FALSE, structure_prior = "expert", edge_scores = scores, max_score = S,
            max_parents = k, lambda_parents = 1)
ctx <- PrepareStructurePrior(ctx, paste0("V", 1:k))
cand1 <- CandidateParents(1, ctx)
subs <- unlist(lapply(0:length(cand1), function(m) if (m == 0) list(integer(0)) else combn(cand1, m, simplify = FALSE)), recursive = FALSE)
expect_close(sum(exp(sapply(subs, LogStructurePrior, outcome = 1, ctx = ctx))), 1, 1e-12, "expert prior sums to one over all parent sets")
ctx_c <- ctx; ctx_c$structure_prior <- "expert+poisson"; ctx_c$lambda_parents <- 1.5
d <- sapply(subs, function(pa) if (is.finite(LogStructurePrior(pa, 1, ctx))) LogStructurePrior(pa, 1, ctx_c) - LogStructurePrior(pa, 1, ctx) - LogPoissonMass(length(pa), 1.5) else 0)
expect_close(d, rep(0, length(d)), 1e-12, "expert+poisson prior = expert prior x Poisson(|pi|)")
expect_true(identical(ctx$edge_status[[1]]$fixed, 2L) && identical(ctx$edge_status[[1]]$uncertain, c(3L, 4L)) && length(ctx$edge_status[[1]]$forbidden) == 0,
            "scores are split into fixed (S), uncertain (1..S-1) and forbidden (0) edges")
expect_true(identical(ctx$edge_status[[2]]$forbidden, 3L), "score 0 makes an edge forbidden")

# --- Hastings ratio with mandatory edges is exact -------------------------------------------------------
fixed <- 2L; unc <- c(3L, 4L, 5L, 6L); F <- 4
exact_q <- function(pa, star) {
  fr <- setdiff(pa, fixed); n <- length(fr); cap <- F - length(fixed); K <- length(unc)
  avail <- ParentMoveAvailability(n, K, cap); M <- sum(avail); if (M == 0) return(0)
  non <- setdiff(unc, fr); q <- 0
  if (avail["add"])      for (x in non) if (key(c(pa, x)) == key(star)) q <- q + 1 / M / length(non)
  if (avail["delete"])   for (x in fr) if (key(setdiff(pa, x)) == key(star)) q <- q + 1 / M / n
  if (avail["exchange"]) for (x in fr) for (y in non) if (key(c(setdiff(pa, x), y)) == key(star)) q <- q + 1 / M / n / length(non)
  q
}
allowed <- unlist(lapply(0:(F - 1), function(m) if (m == 0) list(fixed) else lapply(combn(unc, m, simplify = FALSE), function(z) sort(c(fixed, z)))), recursive = FALSE)
worst <- 0; kept <- TRUE
for (pa in allowed) for (rep in 1:30) {
  pr <- ProposeParentSet(pa, unc, F, fixed)
  if (is.null(pr)) next
  kept <- kept && (fixed %in% pr$parents)
  worst <- max(worst, abs(log(exact_q(pr$parents, pa)) - log(exact_q(pa, pr$parents)) - pr$log_hr))
}
expect_true(kept, "mandatory edges are never removed by a proposal")
expect_true(worst < 1e-10, sprintf("log Hastings ratio with mandatory edges equals the exact proposal ratio (max err %.2g)", worst))

# --- stationary distribution of the proposal + expert prior --------------------------------------------
p_edge <- c(`3` = 0.2, `4` = 0.8, `5` = 0.6, `6` = 0.4)
logL <- setNames(rnorm(length(allowed), 0, 1), sapply(allowed, key))
target <- function(pa) sum(log(p_edge[as.character(intersect(pa, unc))])) + sum(log1p(-p_edge[as.character(setdiff(unc, pa))])) + logL[[key(pa)]]
ex <- exp(sapply(allowed, target)); ex <- ex / sum(ex); names(ex) <- names(logL)
pa <- fixed; counts <- setNames(numeric(length(allowed)), names(logL))
for (it in 1:200000) {
  pr <- ProposeParentSet(pa, unc, F, fixed)
  if (!is.null(pr) && log(runif(1)) < target(pr$parents) - target(pa) + pr$log_hr) pa <- pr$parents
  counts[key(pa)] <- counts[key(pa)] + 1
}
tv <- 0.5 * sum(abs(counts / sum(counts) - ex))
expect_true(tv < 0.01, sprintf("MH chain reproduces the expert-prior target (TV distance %.4f)", tv))

# --- initial network respects the prior ---------------------------------------------------------------
ok <- TRUE
for (rep in 1:200) for (i in 1:k) {
  init <- InitialParents(i, ctx); st <- ctx$edge_status[[i]]
  ok <- ok && all(st$fixed %in% init) && !any(st$forbidden %in% init) && all(init %in% CandidateParents(i, ctx))
}
expect_true(ok, "initial parent sets contain all mandatory and no forbidden edges")
ctx_tight <- ctx; ctx_tight$max_parents <- 2
expect_true(all(sapply(1:200, function(r) length(InitialParents(1, ctx_tight)) <= 2)), "initial parent sets respect the fan-in")

# --- input validation ----------------------------------------------------------------------------------
vars <- paste0("V", 1:k)
err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
base <- list(k = k, self_loop = FALSE, structure_prior = "expert", max_score = S, max_parents = 4, lambda_parents = 1)
expect_true(err(PrepareStructurePrior(c(base, list(edge_scores = NULL)), vars)), "missing edge_scores is an error")
expect_true(err(PrepareStructurePrior(c(base, list(edge_scores = scores * 2)), vars)), "scores above max_score are an error")
expect_true(err(PrepareStructurePrior(c(base, list(edge_scores = scores[1:3, ])), vars)), "wrong dimensions are an error")
b0 <- base; b0$max_parents <- 0
expect_true(err(PrepareStructurePrior(c(b0, list(edge_scores = scores)), vars)), "more mandatory edges than the fan-in is an error")
sh <- scores[c(2, 1, 3, 4), c(2, 1, 3, 4)]
ctx_sh <- PrepareStructurePrior(c(base, list(edge_scores = sh)), vars)
expect_close(unname(ctx_sh$edge_prob), unname(scores / S), 0, "row / column names are matched to the variable names")

# --- exact posterior on complete data, both expert modes -----------------------------------------------
k <- 4
sim <- SimulateData(HomogeneousDBN(k = k, max_parents = 2, coef_range = c(0.1, 0.5)), N = 20, T = 8)
D <- LongToDataArray(sim$data)$D
agg <- AggregateStats(UnitSufficientStats(D, "time"), rep(1L, dim(D)[2] - 1L))
vars <- sim$truth$variables
sc <- matrix(sample(0:5, k * k, replace = TRUE, prob = c(.2, .1, .2, .2, .1, .2)), k, k, dimnames = list(vars, vars))
grid <- seq(log(1e-5), log(1e4), length.out = 600)
for (mode in c("expert", "expert+poisson")) {
  ctx <- PrepareStructurePrior(list(k = k, self_loop = FALSE, structure_prior = mode, edge_scores = sc, max_score = 5,
                                    max_parents = Inf, lambda_parents = 1), vars)
  exact <- matrix(0, k, k)
  for (i in 1:k) {
    cand <- CandidateParents(i, ctx)
    all_sets <- unlist(lapply(0:length(cand), function(m) if (m == 0) list(integer(0)) else combn(cand, m, simplify = FALSE)), recursive = FALSE)
    lw <- sapply(all_sets, function(pa) {
      lp <- LogStructurePrior(pa, i, ctx)
      if (!is.finite(lp)) return(-Inf)
      idx <- c(1L, pa + 1L)
      l <- sapply(grid, function(g) LogMarginalLikelihood(agg, i, idx, numeric(length(idx)), exp(g), 0.01, 0.01) +
                    LogInverseGammaDensity(exp(g), 2, 0.2) + g)
      m <- max(l); m + log(sum(exp(l - m)) * (grid[2] - grid[1])) + lp
    })
    w <- exp(lw - max(lw)); w <- w / sum(w)
    for (r in seq_along(all_sets)) exact[i, all_sets[[r]]] <- exact[i, all_sets[[r]]] + w[r]
  }
  fit <- LUME_DBN(sim$data, epochs = 30000, structure_prior = mode, edge_scores = sc, verbose_every = 0)
  est <- unname(EdgeInclusionProbabilities(fit, burn_in = 0.2, thin = 5))
  expect_close(est, exact, 0.03, sprintf("LUME_DBN (%s) reproduces the exact posterior edge probabilities", mode))
  forb <- which(sc == 0 & row(sc) != col(sc), arr.ind = TRUE); fix <- which(sc == 5 & row(sc) != col(sc), arr.ind = TRUE)
  edges <- EdgeSampleArray(fit)
  expect_true(all(apply(forb, 1, function(rc) all(edges[rc[1], rc[2], ] == 0))), paste(mode, ": forbidden edges never appear"))
  expect_true(all(apply(fix, 1, function(rc) all(edges[rc[1], rc[2], ] == 1))), paste(mode, ": mandatory edges appear in every iteration"))
  expect_true(is.infinite(fit$settings$max_parents), paste(mode, ": max_parents is set to Inf"))
}
w <- tryCatch({ LUME_DBN(sim$data, epochs = 10, structure_prior = "expert", edge_scores = sc, max_parents = 2, verbose_every = 0); FALSE },
              warning = function(w) TRUE)
expect_true(w, "a user-supplied max_parents is reported as ignored with an expert prior")
