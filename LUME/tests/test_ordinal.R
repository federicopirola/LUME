section("Ordinal variables: level parsing, initial latent, truncated sampler, invariant, recovery")
set.seed(51)

# --- PrepareOrdinalColumns: parsing and validation --------------------------------------------------------
df <- data.frame(Sample_Id = 1:6, Time = 0, pain = c("none", "mild", "severe", NA, "mild", "none"))
coded <- PrepareOrdinalColumns(list(pain = c("none", "mild", "severe")), df)
expect_true(identical(coded$pain, c(1L, 2L, 3L, NA, 2L, 1L)), "levels are mapped to their rank in the given order")
err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
expect_true(err(PrepareOrdinalColumns(list(other = c("a", "b")), df)), "an ordinal column absent from `data` is an error")
expect_true(err(PrepareOrdinalColumns(list(pain = c("none", "mild")), df)), "a value not among the given levels is an error")
expect_true(err(PrepareOrdinalColumns(list(pain = c("none", "none", "mild")), df)), "duplicate levels are an error")
expect_true(err(PrepareOrdinalColumns(list(pain = "none"), df)), "fewer than two levels is an error")
expect_true(err(PrepareOrdinalColumns(setNames(list(c("a", "b")), ""), df)), "an unnamed entry is an error")

# --- InitializeOrdinalLatents: order-respecting, roughly standardised initial values ------------------------
N <- 40; T <- 5
D <- array(rnorm(N * (T + 1) * 2), c(N, T + 1, 2), dimnames = list(NULL, NULL, c("X", "ord")))
rank <- matrix(sample(1:4, N * (T + 1), replace = TRUE, prob = c(.4, .3, .2, .1)), N, T + 1)
rank[sample(length(rank), 20)] <- NA
D[, , 2] <- rank
init <- InitializeOrdinalLatents(D, list(ord = c("w", "x", "y", "z")), c("X", "ord"))
obs <- !is.na(rank)
by_rank <- split(init$D[, , 2][obs], rank[obs])
mx <- sapply(by_rank, max); mn <- sapply(by_rank, min)
expect_true(all(mx[-length(mx)] < mn[-1]), "initial latent values are strictly ordered by level, level to level")
expect_true(all(is.na(init$D[, , 2][!obs])), "missing entries are left untouched (still NA) by the initial latent assignment")
expect_true(all(init$info$ord$rank == rank | (is.na(init$info$ord$rank) & is.na(rank))), "the fixed observed-rank map is recorded unchanged")
expect_true(err(InitializeOrdinalLatents(array(NA_real_, c(2, 2, 1), dimnames = list(NULL, NULL, "z")), list(z = c("a", "b")), "z")),
            "an ordinal variable with no observed value at all is an error")

# --- RTruncNorm: samples fall in range and match the truncated normal's mean/variance -----------------------
set.seed(7)
x <- RTruncNorm(rep(0.3, 200000), rep(1.4, 200000), lower = -0.5, upper = 2.1)
expect_true(all(x >= -0.5 & x <= 2.1), "samples always fall within [lower, upper]")
a <- (-0.5 - 0.3) / 1.4; b <- (2.1 - 0.3) / 1.4
Z <- pnorm(b) - pnorm(a)
true_mean <- 0.3 + 1.4 * (dnorm(a) - dnorm(b)) / Z
true_var <- 1.4^2 * (1 + (a * dnorm(a) - b * dnorm(b)) / Z - ((dnorm(a) - dnorm(b)) / Z)^2)
expect_close(mean(x), true_mean, 0.01, "sample mean matches the truncated normal's mean")
expect_close(var(x), true_var, 0.02, "sample variance matches the truncated normal's variance")
one_sided <- RTruncNorm(rep(0, 100000), rep(1, 100000), lower = 1.5)
expect_close(mean(one_sided), dnorm(1.5) / (1 - pnorm(1.5)), 0.01, "one-sided (upper = Inf) truncation is correct")

# --- ResampleOrdinalLatents: the global ordering invariant is maintained after every call -------------------
k <- 3; N <- 15; T <- 6; n_time <- T
D <- array(rnorm(N * (T + 1) * k), c(N, T + 1, k))
rank <- matrix(sample(1:3, N * (T + 1), replace = TRUE), N, T + 1)
rank[sample(length(rank), 15)] <- NA
D[, , 3] <- rank
D <- InitializeOrdinalLatents(D, list(z = c("a", "b", "c")), c("V1", "V2", "z"))$D
D <- InitialImputation(D, min_obs = 3)   # fill the (still-NA) genuinely missing entries, as RunLUME would
info <- list(z = list(index = 3L, levels = c("a", "b", "c"), n_levels = 3L, rank = rank))
states <- list(list(parents = c(2L, 3L), mu = c(0, 0, 0.4, -0.3), sigma2 = 0.8, beta = matrix(c(0, 0, 0.4, -0.3), 1)),
              list(parents = integer(0), mu = c(0.1, 0, 0, 0), sigma2 = 1.1, beta = matrix(c(0.1, 0, 0, 0), 1)),
              list(parents = c(1L), mu = c(0, 0.5, 0, 0), sigma2 = 0.6, beta = matrix(c(0, 0.5, 0, 0), 1)))
segment_of <- function(j, s, t) rep(1L, length(s))
ok <- TRUE
for (it in 1:25) {
  D <- ResampleOrdinalLatents(D, info, states, segment_of, 0, 1)$D
  x <- D[, , 3]
  present <- sort(unique(rank[!is.na(rank)]))
  mx <- sapply(present, function(r) max(x[which(rank == r)]))
  mn <- sapply(present, function(r) min(x[which(rank == r)]))
  ok <- ok && all(mx[-length(present)] <= mn[-1])
}
expect_true(ok, "the global ordering invariant (max of level < min of level above) holds after every one of 25 resampling calls")
D2 <- StandardizeOrdinalColumns(D, info)$D
expect_close(mean(D2[, , 3]), 0, 1e-10, "standardisation gives mean 0")
expect_close(sd(D2[, , 3]), 1, 1e-10, "standardisation gives variance 1")
mx2 <- sapply(present, function(r) max(D2[, , 3][which(rank == r)])); mn2 <- sapply(present, function(r) min(D2[, , 3][which(rank == r)]))
expect_true(all(mx2[-length(present)] <= mn2[-1]), "standardisation (a monotone rescaling) preserves the ordering")

# --- ResampleOrdinalLatents() never touches genuinely missing entries (no level -> no bound to respect) -----
before <- D[, , 3][which(is.na(rank))]
D_after <- ResampleOrdinalLatents(D, info, states, segment_of, 0, 1)$D
after <- D_after[, , 3][which(is.na(rank))]
expect_true(identical(before, after), "genuinely missing entries are left untouched by ResampleOrdinalLatents (they carry no level, hence no bound)")

# --- end-to-end: a simulated continuous variable, discretised, is recovered by LUME_DBN ---------------------
set.seed(9)
sim <- SimulateData(HomogeneousDBN(k = 6, max_parents = 3, coef_range = c(0.3, 1)), N = 50, T = 10)
truth_x1 <- LongToDataArray(sim$data)$D[, , 1]
labels <- c("low", "medium-low", "medium-high", "high")
dat <- sim$data
dat$X_1 <- DiscretizeOrdinal(dat$X_1, labels)   # overwritten in place: keeps the column order, so `fit$variables`
                                                # stays aligned with `sim$truth$adjacency` (row/column order matters
                                                # for EdgeAUCPR/EdgeInclusionProbabilities, which compare by position)
dat <- ApplyMCARMissingness(dat, 0.1)
fit <- LUME_DBN(dat, epochs = 6000, ordinal = list(X_1 = labels), standardize = TRUE, verbose_every = 0)
auc <- EdgeAUCPR(sim$truth$adjacency, EdgeInclusionProbabilities(fit))
expect_true(auc > 0.85, sprintf("structure is still recovered with one ordinal outcome (AUC-PR %.2f)", auc))
i <- match("X_1", fit$variables)
rec <- fit$completed_data[, , i]
truth_std <- (truth_x1 - mean(truth_x1)) / sd(truth_x1)
sp <- suppressWarnings(cor(as.vector(rec), as.vector(truth_std), method = "spearman"))
pe <- cor(as.vector(rec), as.vector(truth_std))
expect_true(sp > 0.8, sprintf("the recovered latent reproduces the rank order of the true (pre-discretisation) values (Spearman %.2f)", sp))
# Pearson is expected to run lower than Spearman here, for two reasons rather than a defect: (i) discretising into
# only 4 levels destroys the WITHIN-level ordering entirely, so the model has no information to place two entries
# of the same level relative to each other beyond what the regression happens to imply; (ii) a properly calibrated
# (not overconfident) missing-value prior gives individual point estimates more freedom, which is the point of the
# earlier missing_prior_var fix but trades away some of the point-estimate correlation for correct interval coverage.
expect_true(pe > 0.6, sprintf("the recovered latent is reasonably close in scale to the standardised true values (Pearson %.2f)", pe))
r_final <- fit$ordinal$rank$X_1
present <- sort(unique(r_final[!is.na(r_final)]))
mx <- sapply(present, function(r) max(rec[which(r_final == r)])); mn <- sapply(present, function(r) min(rec[which(r_final == r)]))
expect_true(all(mx[-length(present)] <= mn[-1]), "the final learned latent representation respects the observed level order")
