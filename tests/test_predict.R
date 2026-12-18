section("PredictLUME: exact predictive distribution of a held-out last-time entry (hand-built DBN fit, original scale)")
set.seed(201)
E <- 4000L
mk_post <- function(beta_row, sigma2, parents) list(
  edges = matrix(rep(as.integer(1:2 %in% parents), each = E), E, 2),
  mu = matrix(beta_row, E, 3, byrow = TRUE), sigma2 = rep(sigma2, E), delta2 = rep(1, E),
  beta = rep(list(matrix(beta_row, 1)), E), changepoints = vector("list", E))
fake <- structure(list(
  model = "DBN", variables = c("X_1", "X_2"), samples = 1:2, times = 0:2, epochs = E, imputation_period = 1L,
  posterior = list(X_1 = mk_post(c(0, 0, 0), 1, integer(0)), X_2 = mk_post(c(0.3, 0.8, 0), 0.25, 1L)),
  allocation = NULL, static = NULL, ordinal = NULL, missing = NULL, completed_data = NULL,
  settings = list(missing_prior_mean = 0, missing_prior_var = Inf),
  standardization = list(mean = c(X_1 = 5, X_2 = 10), sd = c(X_1 = 3, X_2 = 2)), fixed = list()), class = "lume_fit")
nd <- data.frame(Sample_Id = rep(1:2, each = 3), Time = rep(0:2, 2),
                 X_1 = c(5, 6, 8, 5, 5, 5), X_2 = c(10, 11, 12, 10, 10, NA))
nd$X_2[3] <- NA
pr <- PredictLUME(fake, nd, burn_in = 0, thin = 1, warmup_sweeps = 5)
expect_true(nrow(pr$entries) == 2 && all(pr$entries$variable == "X_2"), "PredictLUME infers exactly the NA cells")
# The entry at time 2 is regressed on time 1 (no children at the last time point):
# sample 1: x1 = 6 -> z = 1/3 -> mean z2 = 0.3 + 0.8/3 -> original 10 + 2 * 0.5667; sample 2: x1 = 5 -> z = 0 -> 10.6
s1 <- pr$summary[pr$summary$sample == 2, ]
s0 <- pr$summary[pr$summary$sample == 1, ]
expect_close(s0$mean, 10 + 2 * (0.3 + 0.8 / 3), 0.08, "last-time entry: mean = back-transformed own-regression mean (original scale)")
expect_close(s0$sd, 1.0, 0.06, "last-time entry: sd = sqrt(sigma2) * training sd")
expect_close(s1$mean, 10.6, 0.08, "last-time entry of a second sample, original scale")
cd <- pr$completed_data[match(paste(nd$Sample_Id, nd$Time), paste(pr$completed_data$Sample_Id, pr$completed_data$Time)), ]
expect_true(all(cd$X_2[!is.na(nd$X_2)] == nd$X_2[!is.na(nd$X_2)]), "observed values are untouched")
expect_true(!anyNA(cd$X_2), "completed_data has no NA")
expect_true(inherits(try(PredictLUME(fake, transform(nd, X_2 = 1)), silent = TRUE), "try-error"), "error when nothing to infer")

section("PredictLUME: held-out entries of a fitted GH_static model with an ordinal variable")
set.seed(203)
grp <- SimulateStaticGrouping(100, "continuous", n_groups = 3, range = c(150, 220), name = "ga")
sim <- SimulateData(GroupHeterogeneousDBN(k = 3, n_groups = 3, epsilon = 1, max_parents = 2), N = 100, T = 5, allocation = grp$allocation)
d <- sim$data
d$X_1 <- d$X_1 * 5 + 40
d$X_3 <- DiscretizeOrdinal(d$X_3, c("lo", "mid", "hi"))
tr <- d$Sample_Id <= 80
fit <- LUME_GH_static(d[tr, ], grp$static[grp$static$Sample_Id <= 80, ], "ga", "continuous",
                      ordinal = list(X_3 = c("lo", "mid", "hi")), self_loop = TRUE, standardize = TRUE,
                      epochs = 200, imputation_period = 10, min_group_size = 8, verbose_every = 0)
hold <- d[!tr, ]; hold$X_1[hold$Time == 2] <- NA; hold$X_3[hold$Time == 2] <- NA
pr <- PredictLUME(fit, hold, static = grp$static)
expect_true(nrow(pr$entries) == 40 && setequal(pr$entries$variable, c("X_1", "X_3")), "one entry per held-out cell")
x1 <- pr$summary[pr$summary$variable == "X_1", ]
expect_true(all(x1$mean > 20 & x1$mean < 70), "continuous predictions are on the original scale")
expect_true(all(pr$summary$level[pr$summary$variable == "X_3"] %in% c("lo", "mid", "hi")), "ordinal predictions are original level labels")
expect_true(all(is.na(pr$summary$level[pr$summary$variable == "X_1"])), "continuous entries carry no level")
lp <- tapply(pr$level_probabilities$probability, interaction(pr$level_probabilities$sample, pr$level_probabilities$time), sum)
expect_close(as.numeric(lp), rep(1, length(lp)), 1e-10, "level probabilities sum to one per entry")
expect_true(all(pr$completed_data$X_3 %in% c("lo", "mid", "hi")) && !anyNA(pr$completed_data), "completed_data is fully imputed with valid labels")
obs <- !is.na(hold$X_1)
expect_true(all(pr$completed_data$X_1[obs] == hold$X_1[obs]), "observed continuous values unchanged in completed_data")
pr_ns <- PredictLUME(fit, hold, static = NULL)
expect_true(all(is.na(pr_ns$groups)) && nrow(pr_ns$entries) == 40, "no static information: global mean vectors used for every sample")
st_partial <- grp$static[!(grp$static$Sample_Id %in% c(81, 82)), ]
pr_p <- PredictLUME(fit, hold, static = st_partial)
expect_true(sum(rowSums(is.na(pr_p$groups)) == ncol(pr_p$groups)) == 2, "samples without static data fall back to the global mean vectors")
expect_true(inherits(try(PredictLUME(fit, hold[hold$Time != 3, ][0, ], static = grp$static), silent = TRUE), "try-error"), "empty newdata errors")

section("PredictLUME: the time frame of newdata must be the training one")
expect_true(inherits(try(PredictLUME(fit, rbind(d[!tr, ], transform(d[!tr & d$Time == 5, ], Time = 6, X_1 = NA)), static = grp$static), silent = TRUE), "try-error"),
            "an extra time point is rejected (inference, not forecasting)")
expect_true(inherits(try(PredictLUME(fit, d[!tr & d$Time <= 3, ], static = grp$static), silent = TRUE), "try-error"),
            "a shorter time frame is rejected")
set.seed(205)
sim_nh <- SimulateData(HomogeneousDBN(k = 3, max_parents = 1, coef_range = c(0.3, 1)), N = 20, T = 6)
fit_nh <- LUME_NH(sim_nh$data, standardize = TRUE, epochs = 40, imputation_period = 5, verbose_every = 0)
nh_new <- sim_nh$data[sim_nh$data$Time <= 4, ]; nh_new$X_1[nh_new$Time == 4] <- NA
expect_true(inherits(try(PredictLUME(fit_nh, nh_new), silent = TRUE), "try-error"), "NH: different time grid is rejected")
nh_full <- sim_nh$data; nh_full$X_2[nh_full$Time == 3 & nh_full$Sample_Id <= 5] <- NA
prn <- PredictLUME(fit_nh, nh_full)
expect_true(nrow(prn$entries) == 5, "NH prediction on the training time grid")

section("PredictLUME: a single new sample (array slices must not drop to vectors)")
one <- d[d$Sample_Id == 100, ]; one$X_1[one$Time == 2] <- NA; one$X_3[one$Time == 2] <- NA
pr1 <- PredictLUME(fit, one, static = grp$static[grp$static$Sample_Id == 100, ])
expect_true(nrow(pr1$entries) == 2 && !anyNA(pr1$completed_data) && nrow(pr1$completed_data) == 6, "single-sample newdata works")
pr1b <- PredictLUME(fit, one)
expect_true(nrow(pr1b$entries) == 2, "single sample without static data works")

section("PredictLUME: uniform cutpoints share the gap between levels, \"lower\" gives it to the upper level")
fk <- structure(list(
  model = "DBN", variables = c("Z", "W"), samples = 1:2, times = 0:1, epochs = 2000L, imputation_period = 1L,
  posterior = list(Z = list(edges = matrix(0L, 2000, 2), mu = matrix(0, 2000, 3), sigma2 = rep(1, 2000),
                            beta = rep(list(matrix(0, 1, 3)), 2000)),
                   W = list(edges = matrix(0L, 2000, 2), mu = matrix(0, 2000, 3), sigma2 = rep(1, 2000),
                            beta = rep(list(matrix(0, 1, 3)), 2000))),
  ordinal = list(levels = list(Z = c("a", "b")), rank = list(Z = matrix(c(1L, 2L), 2, 2)),
                 standardization = list(mean = matrix(0, 2000, 1, dimnames = list(NULL, "Z")),
                                        sd = matrix(1, 2000, 1, dimnames = list(NULL, "Z"))),
                 cutpoints = list(Z = matrix(-1, 2000, 1)), cutpoints_upper = list(Z = matrix(1, 2000, 1))),
  settings = list(missing_prior_mean = 0, missing_prior_var = Inf),
  standardization = list(mean = c(Z = NA, W = 0), sd = c(Z = NA, W = 1))), class = "lume_fit")
nd2 <- data.frame(Sample_Id = 1, Time = 0:1, Z = NA, W = 0)
set.seed(207)
pu <- PredictLUME(fk, nd2, burn_in = 0, thin = 1, warmup_sweeps = 0)
pl <- PredictLUME(fk, nd2, burn_in = 0, thin = 1, warmup_sweeps = 0, ordinal_cutpoint = "lower")
z <- pu$draws[, 1]; inside <- z > -1 & z <= 1
# Z ~ N(0, 1) (no parents, flat prior, sigma2 = 1): P(b) = P(z > c) with c ~ U(-1, 1), vs P(z > -1) for "lower"
p_true_u <- integrate(function(c) pnorm(c, lower.tail = FALSE) / 2, -1, 1)$value
pb_u <- mean(pu$levels[, 1] == "b"); pb_l <- mean(pl$levels[, 1] == "b")
expect_close(pb_u, p_true_u, 0.03, "uniform: P(upper level) = average over the gap of P(z > cutpoint) (= 0.5 here)")
expect_close(pb_l, pnorm(-1, lower.tail = FALSE), 0.03, "lower: P(upper level) = P(z > lower end) (= 0.84 here)")
expect_true(any(pu$levels[inside, 1] == "a") && any(pu$levels[inside, 1] == "b"), "uniform: draws inside the gap go to both levels")
zl <- pl$draws[, 1]
expect_true(all(pl$levels[zl > -1, 1] == "b") && all(pl$levels[zl <= -1, 1] == "a"), "lower: every draw inside the gap goes to the upper level")
old_fit <- fk; old_fit$ordinal$cutpoints_upper <- NULL
msg <- tryCatch(PredictLUME(old_fit, nd2, burn_in = 0, thin = 1, warmup_sweeps = 0), message = function(m) conditionMessage(m))
expect_true(is.character(msg) && grepl("lower", msg), "old fits without cutpoints_upper fall back to \"lower\" with a message")
