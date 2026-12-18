# Exactness of the parent-set and changepoint proposals: Hastings ratios and stationary distributions.
section("Parent-set proposal: Hastings ratio and stationarity")
set.seed(2)
K <- 4; F <- 3; cand <- 1:K
subsets <- unlist(lapply(0:F, function(m) if (m == 0) list(integer(0)) else combn(K, m, simplify = FALSE)), recursive = FALSE)
key <- function(x) if (length(x) == 0) "none" else paste(sort(x), collapse = ",")

exact_q <- function(pa, star) {
  n <- length(pa); avail <- ParentMoveAvailability(n, K, F); M <- sum(avail); if (M == 0) return(0)
  non <- setdiff(cand, pa); q <- 0
  if (avail["add"])      for (x in non) if (key(c(pa, x)) == key(star)) q <- q + 1 / M / length(non)
  if (avail["delete"])   for (x in pa) if (key(setdiff(pa, x)) == key(star)) q <- q + 1 / M / n
  if (avail["exchange"]) for (x in pa) for (y in non) if (key(c(setdiff(pa, x), y)) == key(star)) q <- q + 1 / M / n / length(non)
  q
}
worst <- 0
for (pa in subsets) for (rep in 1:30) {
  pr <- ProposeParentSet(pa, cand, F)
  if (is.null(pr)) next
  ref <- log(exact_q(pr$parents, pa)) - log(exact_q(pa, pr$parents))
  worst <- max(worst, abs(ref - pr$log_hr))
}
expect_true(worst < 1e-10, sprintf("log Hastings ratio equals log q(pi*->pi) - log q(pi->pi*) (max err %.2g)", worst))

logL <- setNames(rnorm(length(subsets), 0, 1.5), sapply(subsets, key))
target <- function(pa) LogParentSetPrior(length(pa), 1, F) + logL[[key(pa)]]
exact <- exp(sapply(subsets, target)); exact <- exact / sum(exact); names(exact) <- names(logL)
pa <- integer(0); counts <- setNames(numeric(length(subsets)), names(logL))
for (it in 1:300000) {
  pr <- ProposeParentSet(pa, cand, F)
  if (!is.null(pr) && log(runif(1)) < target(pr$parents) - target(pa) + pr$log_hr) pa <- pr$parents
  counts[key(pa)] <- counts[key(pa)] + 1
}
tv <- 0.5 * sum(abs(counts / sum(counts) - exact))
expect_true(tv < 0.01, sprintf("MH chain reproduces the target over all parent sets (TV distance %.4f)", tv))

section("Changepoint proposal: Hastings ratio and stationarity")
n_time <- 6; C <- 3; positions <- 2:n_time
cps <- unlist(lapply(0:C, function(m) if (m == 0) list(integer(0)) else combn(positions, m, simplify = FALSE)), recursive = FALSE)
exact_qc <- function(cp, star) {
  n <- length(cp); avail <- ChangepointMoveAvailability(n, length(positions), C); M <- sum(avail); if (M == 0) return(0)
  q <- 0
  if (avail["birth"]) { free <- setdiff(positions, cp); for (x in free) if (key(c(cp, x)) == key(star)) q <- q + 1 / M / length(free) }
  if (avail["death"]) for (x in cp) if (key(setdiff(cp, x)) == key(star)) q <- q + 1 / M / n
  if (avail["reallocate"]) for (j in seq_len(n)) {
    left <- if (j > 1) cp[j - 1] else 1; right <- if (j < n) cp[j + 1] else n_time + 1
    free <- if (right - left < 2) integer(0) else setdiff((left + 1):(right - 1), cp[j])
    for (x in free) if (key(c(cp[-j], x)) == key(star)) q <- q + 1 / M / n / length(free)
  }
  q
}
worst <- 0
for (cp in cps) for (rep in 1:30) {
  pr <- ProposeChangepoints(cp, n_time, C)
  if (is.null(pr)) next
  ref <- log(exact_qc(pr$changepoints, cp)) - log(exact_qc(cp, pr$changepoints))
  worst <- max(worst, abs(ref - pr$log_hr))
}
expect_true(worst < 1e-10, sprintf("log Hastings ratio (birth/death/reallocation) is exact (max err %.2g)", worst))
logLc <- setNames(rnorm(length(cps), 0, 1.5), sapply(cps, key))
targetc <- function(cp) LogChangepointPrior(length(cp), n_time, 0.2, C) + logLc[[key(cp)]]
exactc <- exp(sapply(cps, targetc)); exactc <- exactc / sum(exactc); names(exactc) <- names(logLc)
cp <- integer(0); counts <- setNames(numeric(length(cps)), names(logLc))
for (it in 1:300000) {
  pr <- ProposeChangepoints(cp, n_time, C)
  if (!is.null(pr) && log(runif(1)) < targetc(pr$changepoints) - targetc(cp) + pr$log_hr) cp <- pr$changepoints
  counts[key(cp)] <- counts[key(cp)] + 1
}
tv <- 0.5 * sum(abs(counts / sum(counts) - exactc))
expect_true(tv < 0.01, sprintf("MH chain reproduces the target over all changepoint sets (TV distance %.4f)", tv))
