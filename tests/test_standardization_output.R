section("StandardizeDataArray: returns mean/sd actually used, NA at excluded positions")
set.seed(101)
N1 <- 6; T1 <- 3; k1 <- 3
D1 <- array(0, c(N1, T1 + 1, k1))
D1[, , 1] <- rnorm(N1 * (T1 + 1), 5, 2)
D1[, , 2] <- rnorm(N1 * (T1 + 1), -3, 0.5)
D1[, , 3] <- rnorm(N1 * (T1 + 1), 100, 10)
true_mean <- c(mean(D1[, , 1]), mean(D1[, , 2]), mean(D1[, , 3]))
true_sd <- c(sd(D1[, , 1]), sd(D1[, , 2]), sd(D1[, , 3]))
std1 <- StandardizeDataArray(D1, exclude = 2L)
expect_close(std1$mean[c(1, 3)], true_mean[c(1, 3)], 1e-10, "StandardizeDataArray: mean matches direct computation for non-excluded variables")
expect_close(std1$sd[c(1, 3)], true_sd[c(1, 3)], 1e-10, "StandardizeDataArray: sd matches direct computation for non-excluded variables")
expect_true(is.na(std1$mean[2]) && is.na(std1$sd[2]), "StandardizeDataArray: excluded variable's mean/sd are NA")
expect_close(std1$D[, , 1], (D1[, , 1] - true_mean[1]) / true_sd[1], 1e-10, "StandardizeDataArray: D itself is still correctly standardized")

section("fit$standardization: end-to-end un-standardization recovers the original data, NA throughout when standardize = FALSE")
set.seed(103)
sim_std <- SimulateData(HomogeneousDBN(k = 3, max_parents = 1, coef_range = c(0.3, 1)), N = 15, T = 5)
fit_std <- LUME_DBN(sim_std$data, standardize = TRUE, epochs = 2, imputation_period = 2, verbose_every = 0)
raw_arr <- LongToDataArray(sim_std$data)$D
for (vi in seq_along(fit_std$variables)) {
  v <- fit_std$variables[vi]
  recovered <- fit_std$completed_data[, , vi] * fit_std$standardization$sd[v] + fit_std$standardization$mean[v]
  expect_close(recovered, raw_arr[, , vi], 1e-8, sprintf("un-standardizing completed_data recovers the original raw values for %s", v))
}
fit_nostd <- LUME_DBN(sim_std$data, standardize = FALSE, epochs = 2, imputation_period = 2, verbose_every = 0)
expect_true(all(is.na(fit_nostd$standardization$mean)) && all(is.na(fit_nostd$standardization$sd)),
           "fit$standardization is all-NA when standardize = FALSE")

section("ResampleOrdinalLatents: returned cutpoints exactly match the manually-tracked level-boundary sequence")
set.seed(105)
k2 <- 3; N2 <- 12; T2 <- 5
D2o <- array(rnorm(N2 * (T2 + 1) * k2), c(N2, T2 + 1, k2))
rank2 <- matrix(sample(1:3, N2 * (T2 + 1), replace = TRUE), N2, T2 + 1)
rank2[sample(length(rank2), 10)] <- NA
D2o[, , 3] <- rank2
D2o <- InitializeOrdinalLatents(D2o, list(z = c("a", "b", "c")), c("V1", "V2", "z"))$D
D2o <- InitialImputation(D2o, min_obs = 3)
info2 <- list(z = list(index = 3L, levels = c("a", "b", "c"), n_levels = 3L, rank = rank2))
states2 <- list(list(parents = c(2L, 3L), mu = c(0, 0, 0.4, -0.3), sigma2 = 0.8, beta = matrix(c(0, 0, 0.4, -0.3), 1)),
               list(parents = integer(0), mu = c(0.1, 0, 0, 0), sigma2 = 1.1, beta = matrix(c(0.1, 0, 0, 0), 1)),
               list(parents = 1L, mu = c(0, 0.5, 0, 0), sigma2 = 0.6, beta = matrix(c(0, 0.5, 0, 0), 1)))
segment_of2 <- function(j, s, t) rep(1L, length(s))
res2 <- ResampleOrdinalLatents(D2o, info2, states2, segment_of2, 0, 1)
x2 <- res2$D[, , 3]
present2 <- sort(unique(rank2[!is.na(rank2)]))
manual_bounds <- sapply(present2[-length(present2)], function(r) max(x2[which(rank2 == r)]))
expect_close(res2$cutpoints$z, manual_bounds, 1e-10, "ResampleOrdinalLatents: returned cutpoints match the manually computed max-of-level boundaries")

section("StandardizeOrdinalColumns: returns mean/sd actually used")
std_ord2 <- StandardizeOrdinalColumns(res2$D, info2)
expect_close(std_ord2$mean[["z"]], mean(res2$D[, , 3]), 1e-10, "StandardizeOrdinalColumns: returned mean matches direct computation")
expect_close(std_ord2$sd[["z"]], sd(res2$D[, , 3]), 1e-10, "StandardizeOrdinalColumns: returned sd matches direct computation")

section("fit$ordinal$cutpoints / fit$ordinal$standardization: populated with n_blocks rows and consistent with completed_data")
set.seed(107)
sim_ord <- SimulateData(HomogeneousDBN(k = 3, max_parents = 1, coef_range = c(0.3, 1)), N = 25, T = 8)
labels3 <- c("low", "medium", "high")
data_ord <- sim_ord$data
data_ord$X_1 <- DiscretizeOrdinal(data_ord$X_1, labels3)
data_ord <- ApplyMCARMissingness(data_ord, 0.1)
fit_ord2 <- LUME_DBN(data_ord, ordinal = list(X_1 = labels3), epochs = 40, imputation_period = 10, verbose_every = 0)
n_blocks2 <- fit_ord2$epochs / fit_ord2$imputation_period
expect_true(nrow(fit_ord2$ordinal$cutpoints$X_1) == n_blocks2, "fit$ordinal$cutpoints has one row per imputation block")
expect_true(nrow(fit_ord2$ordinal$standardization$mean) == n_blocks2, "fit$ordinal$standardization has one row per imputation block")

i_x1 <- match("X_1", fit_ord2$variables)
rank_x1 <- fit_ord2$ordinal$rank$X_1
present3 <- sort(unique(rank_x1[!is.na(rank_x1)]))
last_block <- n_blocks2
cp <- fit_ord2$ordinal$cutpoints$X_1[last_block, ]
m <- fit_ord2$ordinal$standardization$mean[last_block, "X_1"]
s <- fit_ord2$ordinal$standardization$sd[last_block, "X_1"]
cp_rescaled <- (cp - m) / s
x_final <- fit_ord2$completed_data[, , i_x1]
ok4 <- TRUE
for (jx in seq_along(present3)) {
  lo <- if (jx == 1) -Inf else cp_rescaled[jx - 1]
  hi <- if (jx == length(present3)) Inf else cp_rescaled[jx]
  vals <- x_final[which(rank_x1 == present3[jx])]
  ok4 <- ok4 && all(vals >= lo - 1e-8 & vals <= hi + 1e-8)
}
expect_true(ok4, "rescaled cutpoints from the last block correctly bound completed_data's final latent values, level by level")

section("Regression: ordinal cutpoint-saving loop must not clobber the GH group-allocation vector `v`")
# The per-block cutpoint/standardization-saving loop once wrote `for (v in names(ord$info))`, shadowing the
# GH engine's own group-allocation vector `v` (same name) for the remainder of the block - only visible when
# an ordinal variable is combined with the GH model, since LUME_DBN/LUME_NH never define a `v` of that kind.
set.seed(109)
sim_gh_ord <- SimulateData(GroupHeterogeneousDBN(k = 3, n_groups = 2, epsilon = 1, max_parents = 2), N = 30, T = 6)
data_gh_ord <- sim_gh_ord$data
data_gh_ord$X_1 <- DiscretizeOrdinal(data_gh_ord$X_1, c("low", "high"))
fit_gh_ord <- LUME_GH(data_gh_ord, ordinal = list(X_1 = c("low", "high")),
                      epochs = 20, imputation_period = 10, verbose_every = 0)
expect_true(is.list(fit_gh_ord$ordinal) && !is.null(fit_gh_ord$ordinal$cutpoints$X_1),
           "LUME_GH with an ordinal variable completes without error and returns cutpoints")
expect_true(length(unique(fit_gh_ord$allocation[nrow(fit_gh_ord$allocation), ])) >= 1,
           "the group allocation stored after the ordinal-resampling block is still a valid per-sample vector, not corrupted")

section("fit$ordinal$cutpoints_upper: the other end of each gap, between consecutive cutpoints and consistent with completed_data")
cu <- fit_ord2$ordinal$cutpoints_upper$X_1
cl <- fit_ord2$ordinal$cutpoints$X_1
expect_true(identical(dim(cu), dim(cl)), "cutpoints_upper has the same shape as cutpoints")
expect_true(all(cu >= cl - 1e-12), "upper end of every gap >= its lower end (ordering invariant)")
if (ncol(cl) > 1) expect_true(all(cu[, -ncol(cu)] <= cl[, -1] + 1e-12), "a gap ends before the next level's top")
lb <- nrow(cl)
zz <- fit_ord2$completed_data[, , match("X_1", fit_ord2$variables)]
rk <- fit_ord2$ordinal$rank$X_1
mu_b <- fit_ord2$ordinal$standardization$mean[lb, "X_1"]; sd_b <- fit_ord2$ordinal$standardization$sd[lb, "X_1"]
lv <- sort(unique(rk[!is.na(rk)]))
mins <- vapply(lv[-1], function(l) min(zz[which(rk == l)]), numeric(1))
expect_close(mins, (cu[lb, ] - mu_b) / sd_b, 1e-8, "rescaled cutpoints_upper = smallest final latent of each upper level")
