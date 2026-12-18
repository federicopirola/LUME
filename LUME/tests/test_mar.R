section("DBNMoments: exact mean and covariance of the simulated process")
set.seed(401)
m <- NonHomogeneousDBN(k = 4, changepoints = 3L, epsilon = 0.5, max_parents = 3)
s <- SimulateData(m, N = 40000, T = 5)
A <- LongToDataArray(s$data)$D
mo <- DBNMoments(m, 5, SegmentIndexFromChangepoints(3L, 5))
expect_close(t(apply(A, c(2, 3), mean)), mo$mean, 0.05, "marginal means")
expect_close(cov(A[, 6, ]), mo$cov[, , 6], 0.08, "marginal covariance at the last time point")

section("ApplyMARMissingness: rate, dependence on the parents, MCAR when strength = 0")
set.seed(403)
m <- NonHomogeneousDBN(k = 10, changepoints = EquallySpacedChangepoints(200, 1), epsilon = 0.3)
s <- SimulateData(m, N = 40, T = 200)
full <- as.matrix(s$data[m$variables])
has_pa <- m$variables[rowSums(m$adjacency) > 0]
# Mean (in sd units) of the true values hidden by the mask minus that of the values left observed.
shift <- function(d) mean(vapply(has_pa, function(v) {
  z <- as.vector(scale(full[, v])); mean(z[is.na(d[[v]])]) - mean(z[!is.na(d[[v]])]) }, numeric(1)))
d0 <- ApplyMARMissingness(s$data, 0.3, s$truth, strength = 0)
d8 <- ApplyMARMissingness(s$data, 0.3, s$truth, strength = 0.8)
dn <- ApplyMARMissingness(s$data, 0.3, s$truth, strength = -0.8)
expect_close(attr(d0, "missingness")$realised_rate, 0.3, 0.01, "strength 0: realised rate")
expect_close(attr(d8, "missingness")$realised_rate, 0.3, 0.02, "strength 0.8: realised rate")
expect_close(shift(d0), 0, 0.05, "strength 0 (MCAR): hidden values are like observed ones")
expect_true(shift(d8) > 0.2 && shift(dn) < -0.2, "strength +-0.8: hidden values are systematically higher / lower")
pr <- as.matrix(attr(d8, "missingness")$probability[m$variables])
mk <- is.na(as.matrix(d8[m$variables]))
bins <- cut(pr, c(-0.001, 0.05, 0.2, 0.4, 0.6, 0.8, 1))
expect_close(tapply(mk, bins, mean), tapply(pr, bins, mean), 0.02, "missing frequency matches the reported probability")
t0 <- attr(d8, "missingness")$probability$Time == 0
roots <- setdiff(m$variables, has_pa)
expect_close(as.matrix(pr[t0, ]), 0.3, 1e-10, "t = 0 is missing completely at random")
expect_true(length(roots) > 0 && max(abs(pr[, roots] - 0.3)) < 1e-10, "variables without parents are missing completely at random")
expect_true(identical(d8$Sample_Id, s$data$Sample_Id) && all(d8[m$variables][!mk] == full[!mk]), "observed values and row order unchanged")

section("ApplyMARMissingness: the mechanism depends on observed values only (MAR), unlike driver_values = \"true\" (MNAR)")
Masks <- function(dv, drivers) {
  set.seed(405)
  d1 <- ApplyMARMissingness(s$data, 0.4, s$truth, strength = 0.9, drivers = drivers, driver_values = dv)
  mk <- is.na(as.matrix(d1[m$variables]))
  other <- s$data
  x <- as.matrix(other[m$variables]); x[mk] <- rnorm(sum(mk), 0, 10); other[m$variables] <- x   # change hidden values only
  set.seed(405)
  d2 <- ApplyMARMissingness(other, 0.4, s$truth, strength = 0.9, drivers = drivers, driver_values = dv)
  mean(mk != is.na(as.matrix(d2[m$variables])))
}
expect_true(Masks("observed", "coefficients") == 0 && Masks("observed", "random") == 0, "MAR: changing the hidden values leaves the mask unchanged")
expect_true(Masks("true", "coefficients") > 0.01, "MNAR option: the mask does depend on hidden values")

section("ApplyMARMissingness: single time series, GH models, restricted variables, input checks")
set.seed(407)
s1 <- SimulateData(m, N = 1, T = 200)
d1 <- ApplyMARMissingness(s1$data, 0.2, s1$truth)
expect_true(nrow(s1$data) == 201 && abs(attr(d1, "missingness")$realised_rate - 0.2) < 0.04, "N = 1: simulation and MAR missingness work")
g <- SimulateData(GroupHeterogeneousDBN(k = 5, n_groups = 3, epsilon = 1, max_parents = 2), N = 60, T = 20)
dg <- ApplyMARMissingness(g$data, 0.3, g$truth, variables = c("X_1", "X_2"))
expect_true(!anyNA(dg[c("X_3", "X_4", "X_5")]) && anyNA(dg[c("X_1", "X_2")]), "only the listed variables go missing (GH model)")
Err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
expect_true(Err(ApplyMARMissingness(d1, 0.2, s1$truth)), "incomplete input rejected")
expect_true(Err(ApplyMARMissingness(s1$data, 0.2, s1$truth, strength = 1)), "strength = 1 rejected")

section("TemporalMICE: pooled lagged regression for few / single time series")
set.seed(409)
s1 <- SimulateData(HomogeneousDBN(k = 5, max_parents = 2, coef_range = c(0.5, 0.9)), N = 1, T = 300)
d1 <- ApplyMCARMissingness(s1$data, 0.15)
a <- LongToDataArray(d1)$D; truth_a <- LongToDataArray(s1$data)$D
imp <- TemporalMICE(a)
hid <- is.na(a)
mean_fill <- apply(a, 3, mean, na.rm = TRUE)[slice.index(a, 3)[hid]]
expect_true(!anyNA(imp) && all(imp[!hid] == a[!hid]), "single series: completed, observed values unchanged")
expect_true(sqrt(mean((imp[hid] - truth_a[hid])^2)) < 0.9 * sqrt(mean((mean_fill - truth_a[hid])^2)),
            "single series: clearly better than mean imputation")

section("RandomDBNStructure(n_roots =): fixed roots, at least one root parent for every other node")
OldStructure <- function(k, max_parents = 5) {     # the generator before `n_roots` existed
  ord <- sample.int(k); parents <- vector("list", k)
  for (r in seq_len(k)) {
    earlier <- if (r > 1) ord[seq_len(r - 1)] else integer(0)
    n_par <- sample.int(min(length(earlier), max_parents) + 1L, 1L) - 1L
    parents[[ord[r]]] <- sort(earlier[sample.int(length(earlier), n_par)])
  }
  parents
}
set.seed(501); old <- OldStructure(10); set.seed(501); new <- RandomDBNStructure(10, 5)$parents
expect_true(identical(old, new), "default generator unchanged (same seed, same structure)")
ok <- vapply(1:200, function(r) {
  set.seed(r); st <- RandomDBNStructure(10, 5, n_roots = 3); A <- st$adjacency; np <- rowSums(A)
  roots <- which(np == 0)
  acyclic <- all(diag(A %*% A %*% A %*% A %*% A %*% A %*% A %*% A %*% A %*% A) == 0)   # no path of length 10 in a DAG on 10 nodes
  length(roots) == 3 && all(np[-roots] >= 1 & np[-roots] <= 5) && all(rowSums(A[-roots, roots, drop = FALSE]) >= 1) && acyclic && all(diag(A) == 0)
}, logical(1))
expect_true(all(ok), "n_roots = 3: exactly 3 roots; every other node has 1-5 parents, at least one of them a root; acyclic")
expect_true(inherits(try(RandomDBNStructure(10, 5, n_roots = 10), silent = TRUE), "try-error"), "n_roots must leave non-root nodes")
m3 <- NonHomogeneousDBN(k = 10, changepoints = 50L, n_roots = 3)
expect_true(sum(rowSums(m3$adjacency) == 0) == 3, "model constructors accept n_roots")

section("ApplyRootMARMissingness: roots stay observed, rate, informative root-parent drivers")
set.seed(503)
m <- NonHomogeneousDBN(k = 10, changepoints = EquallySpacedChangepoints(200, 1), epsilon = 0.3, n_roots = 3)
s <- SimulateData(m, N = 40, T = 200)
full <- as.matrix(s$data[m$variables]); roots <- m$variables[rowSums(m$adjacency) == 0]
shift <- function(d, vars) mean(vapply(vars, function(v) {
  z <- as.vector(scale(full[, v])); sg <- sign(mean(z[2:length(z)] * z[-length(z)]))   # (sign irrelevant: reported in absolute value below)
  abs(mean(z[is.na(d[[v]])]) - mean(z[!is.na(d[[v]])])) }, numeric(1)))
d0 <- ApplyRootMARMissingness(s$data, 0.3, s$truth, strength = 0)
d8 <- ApplyRootMARMissingness(s$data, 0.3, s$truth, strength = 0.8)
inc <- attr(d8, "missingness")$incomplete
expect_true(!anyNA(d8[roots]) && all(vapply(inc, function(v) anyNA(d8[[v]]), logical(1))), "roots never missing; every other variable has missing values")
expect_close(attr(d8, "missingness")$realised_rate, 0.3, 0.015, "overall rate = 0.3")
expect_close(attr(d8, "missingness")$rate_within, 0.3 * 10 / 7, 1e-12, "overall rate converted to the rate inside the 7 incomplete variables")
expect_true(shift(d0, inc) < 0.06, "strength 0 (MCAR): hidden values like observed ones")
expect_true(shift(d8, inc) > 3 * shift(d0, inc) + 0.1, "root-parent drivers: hidden values clearly shifted")
pr <- as.matrix(attr(d8, "missingness")$probability[inc]); mk <- is.na(as.matrix(d8[inc]))
bins <- cut(pr, c(-0.001, 0.1, 0.3, 0.5, 0.7, 0.9, 1))
expect_close(tapply(mk, bins, mean), tapply(pr, bins, mean), 0.025, "missing frequency matches the reported probability")
Masks <- function() {
  set.seed(507); a <- ApplyRootMARMissingness(s$data, 0.3, s$truth, strength = 0.9)
  other <- s$data; x <- as.matrix(other[m$variables]); h <- is.na(as.matrix(a[m$variables])); x[h] <- rnorm(sum(h), 0, 9); other[m$variables] <- x
  set.seed(507); b <- ApplyRootMARMissingness(other, 0.3, s$truth, strength = 0.9)
  mean(is.na(as.matrix(a[m$variables])) != is.na(as.matrix(b[m$variables])))
}
expect_true(Masks() == 0, "MAR: changing the hidden values leaves the mask unchanged")
set.seed(509); a0 <- ApplyRootMARMissingness(s$data, 0.3, s$truth, strength = 0)
set.seed(509); a9 <- ApplyRootMARMissingness(s$data, 0.3, s$truth, strength = 0.9)
expect_true(identical(attr(a0, "missingness")$driver_of, attr(a9, "missingness")$driver_of) &&
            all(lengths(attr(a9, "missingness")$driver_of[attr(a9, "missingness")$incomplete]) >= 1), "same drivers at every strength (paired design); every incomplete variable has a root-parent driver")
Err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
expect_true(Err(ApplyRootMARMissingness(s$data, 0.8, s$truth)), "an overall rate above the share of incomplete variables is rejected")
expect_true(Err(ApplyRootMARMissingness(s$data, 0.3, s$truth, variables = roots[1])), "roots cannot be made incomplete")
expect_true(Err(ApplyRootMARMissingness(s$data, 0.3, SimulateData(HomogeneousDBN(k = 4, max_parents = 4, n_roots = NULL, structure = list(variables = paste0("X_", 1:4), parents = lapply(1:4, function(i) if (i == 1) 4L else setdiff(1:4, i)), adjacency = (1 - diag(4)))), N = 2, T = 3)$truth)), "a network without roots is rejected")
sc <- ApplyRootMARMissingness(s$data, 0.2, s$truth, strength = 0.5, rate_scope = "incomplete", weights = "coefficients")
expect_close(attr(sc, "missingness")$realised_rate_within, 0.2, 0.015, "rate_scope = \"incomplete\" with coefficient weights")
