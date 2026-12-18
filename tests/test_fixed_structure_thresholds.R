err <- function(expr) inherits(try(expr, silent = TRUE), "try-error")

section("fixed_structure: UpdateParentSet never fires, edges stay exactly as given for every retained iteration")
set.seed(81)
k1 <- 3
sim1 <- SimulateData(HomogeneousDBN(k = k1, max_parents = 2, coef_range = c(0.3, 1)), N = 20, T = 5)
grp1 <- SimulateStaticGrouping(20, "discrete", n_groups = 2, n_levels = 2)
fixed_mat <- matrix(0L, k1, k1, dimnames = list(sim1$truth$variables, sim1$truth$variables))
diag(fixed_mat) <- 1L
fixed_mat["X_2", "X_1"] <- 1L   # impose X_1 -> X_2 and every self-loop, nothing else
fit_fs <- LUME_GH_static(sim1$data, grp1$static, "static", "discrete", fixed_structure = fixed_mat,
                         self_loop = TRUE, epochs = 50, imputation_period = 10, verbose_every = 0)
for (v in sim1$truth$variables) {
  edges_v <- fit_fs$posterior[[v]]$edges
  expect_true(all(apply(edges_v, 1, function(r) identical(as.integer(r), as.integer(fixed_mat[v, ])))),
             sprintf("fixed_structure: outcome %s's edges match the imposed row in every iteration", v))
}

section("fixed_structure validation: fails fast on bad shape/values/self-loop/mandatory/forbidden conflicts")
bad_shape <- matrix(0L, k1 - 1, k1 - 1)
expect_true(err(LUME_GH_static(sim1$data, grp1$static, "static", "discrete", fixed_structure = bad_shape,
                               self_loop = TRUE, epochs = 1, verbose_every = 0)),
           "wrong-dimension fixed_structure: error")
bad_vals <- fixed_mat; bad_vals["X_1", "X_1"] <- 2L
expect_true(err(LUME_GH_static(sim1$data, grp1$static, "static", "discrete", fixed_structure = bad_vals,
                               self_loop = TRUE, epochs = 1, verbose_every = 0)),
           "non-0/1 fixed_structure values: error")
expect_true(err(LUME_GH_static(sim1$data, grp1$static, "static", "discrete", fixed_structure = fixed_mat,
                               self_loop = FALSE, epochs = 1, verbose_every = 0)),
           "fixed_structure self-loop with self_loop = FALSE: error")

edge_scores1 <- matrix(0L, k1, k1, dimnames = list(sim1$truth$variables, sim1$truth$variables))
diag(edge_scores1) <- 5L
edge_scores1["X_2", "X_1"] <- 5L   # mandatory X_1 -> X_2
edge_scores1["X_3", "X_1"] <- 0L   # forbidden X_1 -> X_3 (explicit for clarity; 0 by default anyway)

missing_mandatory <- fixed_mat; missing_mandatory["X_2", "X_1"] <- 0L
expect_true(err(LUME_GH_static(sim1$data, grp1$static, "static", "discrete", structure_prior = "expert",
                               edge_scores = edge_scores1, fixed_structure = missing_mandatory,
                               self_loop = TRUE, epochs = 1, verbose_every = 0)),
           "fixed_structure missing a mandatory edge: error")
includes_forbidden <- fixed_mat; includes_forbidden["X_3", "X_1"] <- 1L
expect_true(err(LUME_GH_static(sim1$data, grp1$static, "static", "discrete", structure_prior = "expert",
                               edge_scores = edge_scores1, fixed_structure = includes_forbidden,
                               self_loop = TRUE, epochs = 1, verbose_every = 0)),
           "fixed_structure including a forbidden edge: error")
expect_true(!err(LUME_GH_static(sim1$data, grp1$static, "static", "discrete", structure_prior = "expert",
                                edge_scores = edge_scores1, fixed_structure = fixed_mat,
                                self_loop = TRUE, epochs = 2, imputation_period = 2, verbose_every = 0)),
           "fixed_structure consistent with mandatory/forbidden edges: no error")

section("fixed_thresholds: UpdateThresholds never fires, thresholds stay exactly as given for every retained iteration")
set.seed(83)
grp2 <- SimulateStaticGrouping(40, "continuous", n_groups = 3, range = c(24, 32))
sim2 <- SimulateData(GroupHeterogeneousDBN(k = 3, n_groups = 3, epsilon = 1, max_parents = 2), N = 40, T = 6, allocation = grp2$allocation)
spec2 <- list(static = grp2$static, variables = "static", type = "continuous", sample_id = "Sample_Id",
             bounds = NULL, threshold_prior = "exponential+poisson", lambda_threshold = NULL, lambda_count = 1,
             rho_threshold = NULL, max_thresholds = 5, min_group_size = 3, prior_replicate = 1L)
sg2 <- PrepareStaticGrouping(spec2, 1:40)
fixed_positions2 <- sg2$positions[c(1, length(sg2$positions) %/% 2)]
fixed_vals2 <- ThresholdValues(fixed_positions2, sg2$values)

fit_ft <- LUME_GH_static(sim2$data, grp2$static, "static", "continuous", fixed_thresholds = fixed_vals2,
                         max_thresholds = 5, min_group_size = 3, threshold_prior = "exponential+poisson",
                         self_loop = TRUE, epochs = 50, imputation_period = 10, verbose_every = 0)
expect_true(all(sapply(fit_ft$static$thresholds, function(th) identical(sort(th), sort(fixed_vals2)))),
           "fixed_thresholds: thresholds stay exactly as given in every retained iteration")

section("fixed_thresholds validation: fails fast on bad values/min_group_size/max_thresholds/discrete conflict")
expect_true(err(LUME_GH_static(sim2$data, grp2$static, "static", "continuous",
                               fixed_thresholds = 99999, epochs = 1, verbose_every = 0)),
           "fixed_thresholds value not among observed static values: error")
expect_true(err(LUME_GH_static(sim2$data, grp2$static, "static", "continuous",
                               fixed_thresholds = sg2$values[2], min_group_size = 39, epochs = 1, verbose_every = 0)),
           "fixed_thresholds violating min_group_size: error")
too_many <- ThresholdValues(sg2$positions, sg2$values)
expect_true(err(LUME_GH_static(sim2$data, grp2$static, "static", "continuous",
                               fixed_thresholds = too_many, max_thresholds = 1, epochs = 1, verbose_every = 0)),
           "fixed_thresholds exceeding max_thresholds: error")
grp_d <- SimulateStaticGrouping(20, "discrete", n_groups = 2, n_levels = 2)
sim_d <- SimulateData(HomogeneousDBN(k = 2, max_parents = 1), N = 20, T = 4)
expect_true(err(LUME_GH_static(sim_d$data, grp_d$static, "static", "discrete",
                               fixed_thresholds = 1, epochs = 1, verbose_every = 0)),
           "fixed_thresholds with static_type = \"discrete\": error")

section("fixed_structure and fixed_thresholds together: both stay fixed, parameters still vary across iterations")
fixed_mat2 <- matrix(0L, 3, 3, dimnames = list(sim2$truth$variables, sim2$truth$variables))
diag(fixed_mat2) <- 1L
fit_both <- LUME_GH_static(sim2$data, grp2$static, "static", "continuous", fixed_structure = fixed_mat2,
                           fixed_thresholds = fixed_vals2, max_thresholds = 5, min_group_size = 3,
                           self_loop = TRUE, epochs = 50, imputation_period = 10, verbose_every = 0)
for (v in sim2$truth$variables) {
  edges_v <- fit_both$posterior[[v]]$edges
  expect_true(all(apply(edges_v, 1, function(r) identical(as.integer(r), as.integer(fixed_mat2[v, ])))),
             sprintf("combined: outcome %s's edges stay fixed", v))
}
expect_true(all(sapply(fit_both$static$thresholds, function(th) identical(sort(th), sort(fixed_vals2)))),
           "combined: thresholds stay fixed")
sigma2_1 <- fit_both$posterior[[sim2$truth$variables[1]]]$sigma2
expect_true(sd(sigma2_1) > 0,
           "combined: sigma2 (a regression parameter) still varies across iterations - only structure/thresholds are frozen")

section("End-to-end: refitting with a consensus structure/thresholds imposed is about as accurate as search")
set.seed(87)
grp3 <- SimulateStaticGrouping(60, "continuous", n_groups = 3, range = c(24, 32))
sim3 <- SimulateData(GroupHeterogeneousDBN(k = 4, n_groups = 3, epsilon = 1, max_parents = 2), N = 60, T = 8, allocation = grp3$allocation)
fit_search <- LUME_GH_static(sim3$data, grp3$static, "static", "continuous", epochs = 3000, standardize = TRUE, verbose_every = 0)
probs_search <- EdgeInclusionProbabilities(fit_search, burn_in = 0.5, thin = 5)
auc_search <- EdgeAUCPR(sim3$truth$adjacency, probs_search)

consensus_structure <- (probs_search > 0.5) * 1L
diag(consensus_structure) <- 1L
dimnames(consensus_structure) <- dimnames(probs_search)
tp_search <- ThresholdProbabilities(fit_search, burn_in = 0.5, thin = 5)
consensus_thresholds <- tp_search$value[tp_search$probability > 0.5]

fit_fixed <- LUME_GH_static(sim3$data, grp3$static, "static", "continuous",
                            fixed_structure = consensus_structure, fixed_thresholds = consensus_thresholds,
                            self_loop = TRUE, epochs = 3000, standardize = TRUE, verbose_every = 0)
auc_fixed <- EdgeAUCPR(sim3$truth$adjacency, EdgeInclusionProbabilities(fit_fixed, burn_in = 0.5, thin = 5))
expect_true(auc_fixed >= auc_search - 0.05,
           sprintf("refit with imposed consensus structure (AUC-PR %.2f) is about as accurate as search (%.2f)", auc_fixed, auc_search))

ari_search <- AdjustedRandIndex(fit_search$allocation[fit_search$epochs, ], sim3$truth$allocation)
ari_fixed <- AdjustedRandIndex(fit_fixed$allocation[fit_fixed$epochs, ], sim3$truth$allocation)
expect_true(ari_fixed >= ari_search - 0.1,
           sprintf("refit's final grouping (ARI %.2f) is about as accurate as search's (ARI %.2f)", ari_fixed, ari_search))
