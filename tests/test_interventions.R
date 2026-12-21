section("Interventions: graph surgery cuts the intervened cell from its parent's full conditional (exact, hand-built DBN)")
# X_1 has no parents, X_1^0..: N(0, 1); X_2^t = 0.3 + 0.8 X_1^{t-1} + N(0, 0.25). Original scale: X_1 = 5 + 3 z, X_2 = 10 + 2 z.
set.seed(301)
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
# X_1 at time 1 missing, X_2 at time 2 observed high (z = 2) -> observationally X_1^1 is pulled upwards.
nd <- data.frame(Sample_Id = 1, Time = 0:2, X_1 = c(5, NA, 5), X_2 = c(10, 10, 14))
obs <- PredictLUME(fake, nd, burn_in = 0, thin = 1, warmup_sweeps = 5)
prec <- 1 + 0.8^2 / 0.25; m_obs <- (0.8 * (2 - 0.3) / 0.25) / prec
expect_close(obs$summary$mean, 5 + 3 * m_obs, 0.1, "observational: X_1^1 informed by its child X_2^2")
do <- PredictLUME(fake, nd, burn_in = 0, thin = 1, warmup_sweeps = 5,
                  interventions = list(X_2 = list(value = 14, times = 2)))
expect_close(do$summary$mean, 5, 0.12, "do(X_2^2): X_1^1 no longer informed by the intervened child (mean = own regression)")
expect_close(do$summary$sd, 3, 0.1, "do(X_2^2): X_1^1 sd = its own regression's")
expect_true(nrow(do$interventions) == 1 && do$interventions$variable == "X_2", "intervened cells are reported")

section("Interventions: the effect propagates to the children; later observations are dropped")
nd2 <- data.frame(Sample_Id = 1, Time = 0:2, X_1 = c(5, 5, 5), X_2 = c(10, 10, 10))
msg <- NULL
p2 <- withCallingHandlers(PredictLUME(fake, nd2, burn_in = 0, thin = 1, warmup_sweeps = 5,
                                      interventions = list(X_1 = list(value = 8, times = 1))),
                          message = function(m) { msg <<- c(msg, conditionMessage(m)); invokeRestart("muffleMessage") })
expect_true(any(grepl("set to NA", msg)) && any(grepl("replaced", msg)), "messages: observations dropped, observed value replaced")
expect_true(setequal(paste(p2$entries$variable, p2$entries$time), c("X_1 2", "X_2 2")), "observations after the first intervened time are inferred")
x22 <- p2$summary[p2$summary$variable == "X_2", ]
expect_close(x22$mean, 10 + 2 * (0.3 + 0.8 * 1), 0.06, "do(X_1^1 = +1 sd): X_2^2 mean = regression on the intervened value")
expect_close(x22$sd, 1, 0.05, "X_2^2 sd = residual sd")
cd <- p2$completed_data
expect_true(cd$X_1[cd$Time == 1] == 8 && cd$X_2[cd$Time == 1] == 10, "completed_data: intervened value, kept history")
p2k <- PredictLUME(fake, transform(nd2, X_2 = c(10, 10, NA)), burn_in = 0, thin = 1, warmup_sweeps = 5,
                   interventions = list(X_1 = list(value = 8, times = 1)), after_intervention = "keep")
expect_true(nrow(p2k$entries) == 1, "after_intervention = \"keep\": later observations are conditioned on")

section("Interventions: dynamic regimes, per-sample interventions and input checks")
nd3 <- data.frame(Sample_Id = rep(1:2, each = 3), Time = rep(0:2, 2), X_1 = NA, X_2 = NA)
p3 <- PredictLUME(fake, nd3, burn_in = 0, thin = 1, n_draws = 50, warmup_sweeps = 0,
                  interventions = list(X_1 = list(value = 2, times = 0), X_1 = list(value = c(8, 11), times = 1:2, samples = 2)))
expect_true(nrow(p3$interventions) == 4 && !any(p3$entries$variable == "X_1" & p3$entries$sample == 2 & p3$entries$time > 0),
            "repeated names = several interventions on one variable; value per time point; restricted to samples")
bad <- function(iv) inherits(try(PredictLUME(fake, nd3, burn_in = 0, thin = 1, n_draws = 5, interventions = iv), silent = TRUE), "try-error")
expect_true(bad(list(X_9 = 1)), "unknown variable rejected")
expect_true(bad(list(X_1 = list(value = 1, times = 7))), "unknown time rejected")
expect_true(bad(list(X_1 = list(value = 1:2, times = 0:2))), "value length mismatch rejected")
expect_true(bad(list(X_1 = list(value = 1, times = 1), X_1 = list(value = 2, times = 1))), "conflicting interventions rejected")
expect_true(bad(list(X_1 = list(value = 1, time = 1))), "misspelled field rejected")
fb <- fake; fb$variable_bounds <- rbind(c(0, 10), c(-Inf, Inf))
expect_true(inherits(try(PredictLUME(fb, nd3, burn_in = 0, thin = 1, n_draws = 5, interventions = list(X_1 = 20)), silent = TRUE), "try-error"),
            "intervened value outside the plausible range rejected")

section("Interventions on an ordinal variable: latent drawn inside the intervened level")
# Z ordinal (lo/hi, cutpoint 0), no parents; W^t = 0.3 + 0.8 Z^{t-1} + N(0, 0.25), original scale W = 10 + 2 w.
fko <- fake
fko$variables <- c("Z", "W"); names(fko$posterior) <- c("Z", "W")
fko$standardization <- list(mean = c(Z = NA, W = 10), sd = c(Z = NA, W = 2))
fko$ordinal <- list(levels = list(Z = c("lo", "hi")), rank = list(Z = matrix(c(1L, 2L), 2, 2)),
                    standardization = list(mean = matrix(0, E, 1, dimnames = list(NULL, "Z")),
                                           sd = matrix(1, E, 1, dimnames = list(NULL, "Z"))),
                    cutpoints = list(Z = matrix(0, E, 1)), cutpoints_upper = list(Z = matrix(0, E, 1)))
ndo <- data.frame(Sample_Id = 1, Time = 0:2, Z = "lo", W = c(10, 10, NA))
pr_r <- PredictLUME(fko, ndo, burn_in = 0, thin = 1, warmup_sweeps = 0, interventions = list(Z = list(value = "hi", times = 1)))
pr_m <- PredictLUME(fko, ndo, burn_in = 0, thin = 1, warmup_sweeps = 0, interventions = list(Z = list(value = "hi", times = 1)),
                    intervention_latent = "mean")
w_r <- pr_r$summary[pr_r$summary$variable == "W" & pr_r$summary$time == 2, ]
w_m <- pr_m$summary[pr_m$summary$variable == "W" & pr_m$summary$time == 2, ]
hn_mean <- sqrt(2 / pi); hn_var <- 1 - 2 / pi
expect_close(w_r$mean, 10 + 2 * (0.3 + 0.8 * hn_mean), 0.06, "random latent: child mean uses E[z | z > 0]")
expect_close(w_r$sd, 2 * sqrt(0.25 + 0.64 * hn_var), 0.06, "random latent: child sd includes the within-level spread")
expect_close(w_m$mean, 10 + 2 * (0.3 + 0.8 * hn_mean), 0.06, "mean latent: same child mean")
expect_close(w_m$sd, 1, 0.05, "mean latent: child sd = residual sd only")
expect_true(pr_r$completed_data$Z[pr_r$completed_data$Time == 1] == "hi", "completed_data shows the intervened level")
expect_true(inherits(try(PredictLUME(fko, ndo, burn_in = 0, thin = 1, n_draws = 5, interventions = list(Z = "mid")), silent = TRUE), "try-error"),
            "unknown ordinal level rejected")

section("Baseline: Gaussian t = 0 distribution fitted to the training data, conditional on observed t = 0 values")
set.seed(303)
n_tr <- 3000
x10 <- rnorm(n_tr); x20 <- 0.9 * x10 + rnorm(n_tr, 0, sqrt(0.19))
fkb <- fake; fkb$completed_data <- array(c(x10, x10, x10, x20, x20, x20), c(n_tr, 3, 2))
ndb <- data.frame(Sample_Id = 1, Time = 0:2, X_1 = c(8, 5, 5), X_2 = c(NA, 10, 10))
pb <- PredictLUME(fkb, ndb, burn_in = 0, thin = 1, warmup_sweeps = 5, baseline = "gaussian")
cf <- coef(lm(x20 ~ x10)); rs <- sd(resid(lm(x20 ~ x10)))   # the baseline fitted to the training t = 0 values
expect_close(pb$summary$mean, 10 + 2 * (cf[1] + cf[2]), 0.08, "missing X_2^0: mean = conditional baseline mean given X_1^0")
expect_close(pb$summary$sd, 2 * rs, 0.06, "missing X_2^0: sd = conditional baseline sd")
pb0 <- PredictLUME(fkb, ndb, burn_in = 0, thin = 1, warmup_sweeps = 5, baseline = "gaussian",
                   interventions = list(X_1 = list(value = 8, times = 0)), after_intervention = "keep")
expect_close(pb0$summary$mean, 10 + 2 * mean(x20), 0.1, "do(X_1^0): X_2^0 no longer informed by X_1^0 (baseline marginal)")
expect_close(pb0$summary$sd, 2 * sd(x20), 0.08, "do(X_1^0): X_2^0 sd = marginal baseline sd")

section("InterventionalContrast: per-draw contrast between regimes")
set.seed(305)
ndc <- data.frame(Sample_Id = rep(c("a", "b"), each = 3), Time = rep(0:2, 2), X_1 = 5, X_2 = 10)
ic <- InterventionalContrast(fake, ndc, regimes = list(low = list(X_1 = list(value = 2, times = 1)),
                                                       high = list(X_1 = list(value = 8, times = 1))),
                             target = list(variable = "X_2", times = 2), replicates = 40, burn_in = 0, thin = 20,
                             warmup_sweeps = 2, baseline = "prior")
avg <- ic$contrasts[ic$contrasts$sample == "(average)", ]
expect_close(avg$mean, 2 * 0.8 * 2, 0.1, "contrast of expected values = 2 sd * coefficient * original sd")
expect_true(avg$prob_positive == 1 && nrow(ic$contrasts) == 3, "one contrast per sample plus the average")
ic_p <- InterventionalContrast(fake, ndc, regimes = list(low = list(X_1 = list(value = 2, times = 1)),
                                                         high = list(X_1 = list(value = 8, times = 1))),
                               target = list(variable = "X_2", times = 2, threshold = 11), replicates = 40,
                               burn_in = 0, thin = 20, warmup_sweeps = 2, baseline = "prior")
p_hi <- pnorm(11, 10 + 2 * 1.1, 1, lower.tail = FALSE); p_lo <- pnorm(11, 10 + 2 * (0.3 - 0.8), 1, lower.tail = FALSE)
expect_close(ic_p$contrasts$mean[ic_p$contrasts$sample == "(average)"], p_hi - p_lo, 0.04, "contrast of probabilities above a threshold")
ico <- InterventionalContrast(fko, data.frame(Sample_Id = 1, Time = 0:2, Z = "lo", W = 10),
                              regimes = list(lo = list(Z = list(value = "lo", times = 1)), hi = list(Z = list(value = "hi", times = 1))),
                              target = list(variable = "W", times = 2), replicates = 40, burn_in = 0, thin = 20,
                              warmup_sweeps = 0, baseline = "prior")
expect_close(ico$contrasts$mean, 2 * 0.8 * 2 * sqrt(2 / pi), 0.12, "ordinal regimes: contrast = coefficient x gap between the level means")
expect_true(inherits(try(InterventionalContrast(fake, transform(ndc, X_2 = 10), regimes = list(a = NULL, b = list(X_1 = 1)),
                                                target = list(variable = "X_2", times = 2), replicates = 2, burn_in = 0, thin = 100),
                         silent = TRUE), "try-error"), "an observed (non-dropped) target is rejected")

section("Interventions on a fitted GH_static model with an ordinal variable (smoke test)")
set.seed(307)
grp <- SimulateStaticGrouping(60, "continuous", n_groups = 2, range = c(150, 220), name = "ga")
sim <- SimulateData(GroupHeterogeneousDBN(k = 3, n_groups = 2, epsilon = 1, max_parents = 2), N = 60, T = 4, allocation = grp$allocation)
d <- sim$data
d$X_3 <- DiscretizeOrdinal(d$X_3, c("lo", "mid", "hi"))
fit <- LUME_GH_static(d, grp$static, "ga", "continuous", ordinal = list(X_3 = c("lo", "mid", "hi")), self_loop = TRUE,
                      standardize = TRUE, epochs = 60, imputation_period = 10, min_group_size = 8, verbose_every = 0)
newp <- data.frame(Sample_Id = c("p1", "p2"), Time = rep(0:4, each = 2), X_1 = NA, X_2 = NA, X_3 = NA)
newp <- newp[order(newp$Sample_Id, newp$Time), ]
st_new <- data.frame(Sample_Id = c("p1", "p2"), ga = c(160, 210))
icg <- InterventionalContrast(fit, newp, static = st_new,
                              regimes = list(lo = list(X_3 = list(value = "lo", times = 1:3)), hi = list(X_3 = list(value = "hi", times = 1:3))),
                              target = list(variable = "X_1", times = 4), replicates = 5, n_draws = 10, warmup_sweeps = 5)
expect_true(nrow(icg$contrasts) == 3 && all(is.finite(icg$contrasts$mean)), "GH_static + ordinal + gaussian baseline with static: runs")
pg <- PredictLUME(fit, newp, static = st_new, baseline = "gaussian", n_draws = 10, warmup_sweeps = 5)
expect_true(pg$baseline == "gaussian" && !anyNA(pg$completed_data), "observational prediction with the gaussian baseline")
