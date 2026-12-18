# Structure-recovery metrics. `truth` is the true k x k adjacency matrix (rows = children,
# columns = parents) and `probs` the matrix of posterior edge inclusion probabilities.

.OffDiagonal <- function(m, self_loop = FALSE) if (self_loop) as.vector(m) else m[row(m) != col(m)]

# Area under the precision-recall curve of the edge scores (PRROC, integral definition).
EdgeAUCPR <- function(truth, probs, self_loop = FALSE) {
  y <- .OffDiagonal(truth, self_loop); s <- .OffDiagonal(probs, self_loop)
  if (!requireNamespace("PRROC", quietly = TRUE)) stop("Package 'PRROC' is required for EdgeAUCPR().")
  PRROC::pr.curve(scores.class0 = s[y == 1], scores.class1 = s[y == 0])$auc.integral
}

EdgePrecisionRecall <- function(truth, probs, threshold = 0.5, self_loop = FALSE) {
  y <- .OffDiagonal(truth, self_loop); pred <- .OffDiagonal(probs, self_loop) >= threshold
  tp <- sum(pred & y == 1); fp <- sum(pred & y == 0); fn <- sum(!pred & y == 1)
  c(precision = if (tp + fp > 0) tp / (tp + fp) else NA_real_,
    recall = if (tp + fn > 0) tp / (tp + fn) else NA_real_)
}

# Pairwise similarity of the networks of several groups from their inclusion probabilities.
NetworkSimilarity <- function(p_x, p_y, self_loop = FALSE) {
  a <- .OffDiagonal(p_x, self_loop); b <- .OffDiagonal(p_y, self_loop)
  eps <- 1e-12
  kl <- function(p, q) { p <- pmin(pmax(p, eps), 1 - eps); q <- pmin(pmax(q, eps), 1 - eps)
    p * log2(p / q) + (1 - p) * log2((1 - p) / (1 - q)) }
  c(R2 = suppressWarnings(cor(a, b))^2, L1 = mean(abs(a - b)), L2 = mean((a - b)^2),
    KL = mean(kl(a, b) + kl(b, a)) / 2)
}

# Adjusted Rand index between two allocation vectors (group recovery in simulations).
AdjustedRandIndex <- function(u, v) {
  tab <- table(u, v)
  choose2 <- function(x) x * (x - 1) / 2
  n <- sum(tab); expected <- sum(choose2(rowSums(tab))) * sum(choose2(colSums(tab))) / choose2(n)
  maxi <- (sum(choose2(rowSums(tab))) + sum(choose2(colSums(tab)))) / 2
  if (maxi == expected) return(1)
  (sum(choose2(tab)) - expected) / (maxi - expected)
}
