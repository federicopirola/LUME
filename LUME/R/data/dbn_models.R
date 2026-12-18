# Generative DBN models (structure + coefficients), independent of any dataset.
# A model is a list of class "lume_dbn_model":
#   type          "DBN", "NH" or "GH"
#   variables     variable names
#   adjacency     k x k binary matrix, rows = children (outcomes), columns = parents
#   coefficients  list over outcomes of H x (k + 1) matrices in the full covariate space (column 1 = intercept);
#                 H = 1 (DBN), number of segments (NH) or number of groups (GH)
#   noise_var     noise variance of every regression
#   changepoints  (NH) positions t in 2..T at which a new segment starts: one vector shared by all outcomes, or a named
#                 list with one vector per outcome
# Data are drawn from a model with SimulateData().

# Random structure with at most `max_parents` parents per node; a random topological ordering
# (parents come earlier in the order) prevents unbounded feedback amplification.
#
# `n_roots` (default NULL: as above, the number of nodes without parents is random): fixes the number of root
# nodes (no parents). The first `n_roots` nodes of the ordering are the roots; every other node gets between 1 and
# `max_parents` parents among the nodes before it - at least one, unlike the default - and at least one of them is
# a root. Used for missingness driven by always-observed roots (ApplyRootMARMissingness()).
RandomDBNStructure <- function(k, max_parents = 5, variables = paste0("X_", seq_len(k)), n_roots = NULL) {
  ord <- sample.int(k)
  parents <- vector("list", k)
  if (!is.null(n_roots)) {
    if (n_roots < 1 || n_roots >= k) stop("`n_roots` must be between 1 and k - 1.")
    for (r in seq_len(k)) {
      if (r <= n_roots) { parents[[ord[r]]] <- integer(0); next }
      earlier <- ord[seq_len(r - 1)]
      roots <- ord[seq_len(n_roots)]
      n_par <- sample.int(min(length(earlier), max_parents), 1L)
      first <- roots[sample.int(n_roots, 1L)]                       # a root parent is guaranteed
      rest <- setdiff(earlier, first)
      parents[[ord[r]]] <- sort(c(first, rest[sample.int(length(rest), n_par - 1L)]))
    }
  } else for (r in seq_len(k)) {
    earlier <- if (r > 1) ord[seq_len(r - 1)] else integer(0)
    n_par <- sample.int(min(length(earlier), max_parents) + 1L, 1L) - 1L
    parents[[ord[r]]] <- sort(earlier[sample.int(length(earlier), n_par)])
  }
  adjacency <- matrix(0L, k, k, dimnames = list(variables, variables))
  for (i in seq_len(k)) adjacency[i, parents[[i]]] <- 1L
  list(variables = variables, parents = parents, adjacency = adjacency)
}

EquallySpacedChangepoints <- function(T, n_changepoints) {
  if (n_changepoints == 0) return(integer(0))
  unique(as.integer(round(seq(1, T + 1, length.out = n_changepoints + 2))[2:(n_changepoints + 1)]))
}

# Random changepoints: `n_changepoints` positions in 2..T (a changepoint t is the first transition of a new segment, as in
# EquallySpacedChangepoints()) drawn uniformly among the configurations in which every segment - including the first and
# the last - spans at least `min_distance` transitions (so consecutive changepoints are at least `min_distance` apart).
# n_sets = 1: an integer vector (to be shared by all regressions); n_sets > 1: a list of n_sets independent draws
# (e.g. n_sets = k: one set per regression, see NonHomogeneousDBN).
RandomChangepoints <- function(T, n_changepoints, min_distance = 10, n_sets = 1) {
  if (n_changepoints == 0) return(if (n_sets == 1) integer(0) else rep(list(integer(0)), n_sets))
  slack <- T - (n_changepoints + 1L) * min_distance
  if (slack < 0) stop("No room for ", n_changepoints, " changepoints at distance ", min_distance, " in T = ", T, ".")
  one <- function() {
    u <- sort(sample.int(slack + n_changepoints, n_changepoints))       # stars and bars: uniform over the valid sets
    as.integer(u - seq_len(n_changepoints) + seq_len(n_changepoints) * min_distance + 1L)
  }
  if (n_sets == 1) one() else lapply(seq_len(n_sets), function(i) one())
}

.FullSpaceCoefficients <- function(parents, values, k) {
  out <- matrix(0, nrow(values), k + 1L)
  out[, c(1L, parents + 1L)] <- values
  out
}

# beta*_h ~ N(mu, eps^2 I) around a global mean mu ~ N(0, I); optionally rescaled to unit Euclidean norm.
.CoupledCoefficients <- function(n_parents, H, epsilon, normalise) {
  mu <- rnorm(n_parents + 1L)
  raw <- matrix(rnorm(H * (n_parents + 1L), rep(mu, each = H), epsilon), nrow = H)
  if (normalise) raw <- raw / sqrt(rowSums(raw^2))
  raw
}

.NewDBNModel <- function(type, structure, coefficients, noise_var, ...) {
  structure(c(list(type = type, variables = structure$variables, adjacency = structure$adjacency,
                   parents = structure$parents, coefficients = coefficients, noise_var = noise_var), list(...)),
            class = "lume_dbn_model")
}

# Homogeneous DBN: independent coefficients with random sign and magnitude in `coef_range`.
HomogeneousDBN <- function(k = 10, max_parents = 5, coef_range = c(0.1, 1), noise_var = 1,
                           structure = RandomDBNStructure(k, max_parents, n_roots = n_roots), n_roots = NULL) {
  coefficients <- lapply(seq_len(k), function(i) {
    m <- length(structure$parents[[i]]) + 1L
    vals <- matrix(sample(c(-1, 1), m, replace = TRUE) * runif(m, coef_range[1], coef_range[2]), nrow = 1)
    .FullSpaceCoefficients(structure$parents[[i]], vals, k)
  })
  .NewDBNModel("DBN", structure, coefficients, noise_var)
}

# Globally coupled NH-DBN: segment coefficients centred on outcome-specific global means. `changepoints` is a vector
# shared by all outcomes (see EquallySpacedChangepoints(), RandomChangepoints()) or a list with one vector per
# outcome (changepoints that differ across regressions; RandomChangepoints(n_sets = k)). The coefficients drawn
# depend on the number of segments only, not on where the changepoints are.
NonHomogeneousDBN <- function(k = 10, changepoints, epsilon = 0.3, max_parents = 5, noise_var = 1,
                              normalise = TRUE, structure = RandomDBNStructure(k, max_parents, n_roots = n_roots),
                              n_roots = NULL) {
  per_outcome <- is.list(changepoints)
  if (per_outcome && length(changepoints) != k) stop("`changepoints` as a list needs one element per outcome (k = ", k, ").")
  cps <- if (per_outcome) lapply(changepoints, function(x) sort(as.integer(x))) else rep(list(as.integer(changepoints)), k)
  coefficients <- lapply(seq_len(k), function(i) {
    vals <- .CoupledCoefficients(length(structure$parents[[i]]), length(cps[[i]]) + 1L, epsilon, normalise)
    .FullSpaceCoefficients(structure$parents[[i]], vals, k)
  })
  .NewDBNModel("NH", structure, coefficients, noise_var,
               changepoints = if (per_outcome) setNames(cps, structure$variables) else as.integer(changepoints))
}

# GH-DBN: one common structure, `n_groups` sets of coefficients centred on a global mean.
# Which sample belongs to which group is decided when data are simulated.
GroupHeterogeneousDBN <- function(k = 10, n_groups = 3, epsilon = 0.5, max_parents = 5, noise_var = 1,
                                  normalise = TRUE, structure = RandomDBNStructure(k, max_parents, n_roots = n_roots),
                                  n_roots = NULL) {
  coefficients <- lapply(seq_len(k), function(i) {
    vals <- .CoupledCoefficients(length(structure$parents[[i]]), n_groups, epsilon, normalise)
    .FullSpaceCoefficients(structure$parents[[i]], vals, k)
  })
  .NewDBNModel("GH", structure, coefficients, noise_var, n_groups = n_groups)
}
