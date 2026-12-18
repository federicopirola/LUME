# Example and parameter reference: simulate data for the three scenarios (DBN, NH-DBN, GH-DBN),
# learn the networks with LUME_DBN / LUME_NH / LUME_GH and evaluate the results.
#
#   Rscript LUME/example.R      (about 1-2 minutes)
#
# Every argument of the simulators, of the three learning functions and of the summaries is set
# explicitly below with its meaning; the values shown are the defaults unless stated.
# Plots are written to LUME/example_output/.

# Locate this file regardless of how it was launched (Rscript, source() from an R/RStudio session, from any
# working directory) - the same detection load_all.R itself uses, so both always find LUME/.
.ExampleFile <- local({
  frames <- sys.frames()
  ofile <- NULL
  for (f in rev(frames)) if (!is.null(f$ofile)) { ofile <- f$ofile; break }
  if (is.null(ofile)) {
    args <- commandArgs(FALSE)
    m <- sub("^--file=", "", args[grep("^--file=", args)])
    ofile <- if (length(m)) m[1] else NULL
  }
  if (!is.null(ofile)) normalizePath(ofile) else "example.R"
})
source(file.path(dirname(.ExampleFile), "load_all.R"))
out_dir <- file.path(.LumeRoot, "example_output")
dir.create(out_dir, showWarnings = FALSE)
set.seed(2026)

# =============================================================================================
# 1. DATA GENERATION (model definition and data simulation are separate steps)
# =============================================================================================
# Arguments shared by all model constructors (HomogeneousDBN, NonHomogeneousDBN, GroupHeterogeneousDBN):
#   k              number of variables (nodes of the network)
#   max_parents    maximum number of parents per node in the true network (random structure with a
#                  random topological order, so the generated series stay stable)
#   noise_var      variance of the Gaussian noise of every regression
#   structure      optional: a fixed structure from RandomDBNStructure(k, max_parents)
# HomogeneousDBN:
#   coef_range     coefficients have a random sign and a magnitude uniform in this range
# NonHomogeneousDBN / GroupHeterogeneousDBN (segment- / group-specific coefficients):
#   epsilon        sd of the coefficients of each segment/group around a common global mean vector
#                  (small = similar segments/groups, large = very different)
#   normalise      rescale each coefficient vector (intercept + parents) to unit Euclidean norm
#                  which avoids extreme values but can make parent effects weak
# NonHomogeneousDBN:
#   changepoints   positions t in 2..T at which a new segment starts (shared by all variables);
#                  EquallySpacedChangepoints(T, n) gives n equally spaced ones
# GroupHeterogeneousDBN:
#   n_groups       number of latent groups (which sample is in which group is drawn by SimulateData)
# SimulateData(model, N, T, dirichlet_alpha):
#   N              number of samples (subjects / replicates);  T  number of transitions (times 0..T)
#   dirichlet_alpha (GH only) concentration of the Dirichlet law of the group sizes (large = balanced)
# ApplyMCARMissingness(data, rate):
#   rate           probability that each entry is set to NA, independently (missing completely at random)
miss_rate <- 0.2

# =============================================================================================
# 2. HYPERPARAMETERS OF THE LEARNING FUNCTIONS
# =============================================================================================
# Shared by LUME_DBN, LUME_NH and LUME_GH.
hyper_common <- list(
  # -- MCMC ---------------------------------------------------------------------------------------
  epochs = 5000,             # number of MCMC iterations E; for real analyses use e.g. 20000 with 10000 burn-in
  imputation_period = 10,    # E_M: missing values are re-imputed every E_M iterations (epochs must be a
                             # multiple); for GH the allocation vector is also updated E_M times per block
  verbose_every = 0,         # print progress every this many epochs (0 = silent)
  # -- noise variance:  sigma2 ~ Inverse-Gamma(a_sigma, b_sigma) -----------------------------------
  a_sigma = 0.01,            # shape (weakly informative)
  b_sigma = 0.01,            # rate
  # -- coefficient dispersion: beta ~ N(mu, sigma2 * delta2 * I),  delta2 ~ Inverse-Gamma(alpha_delta, beta_delta)
  #    (small values shrink the coefficients strongly)
  alpha_delta = 2,           # shape - a single value applies to every outcome (as here), or a length-k vector
  beta_delta = 0.2,          # rate  - (k = number of fitted variables) sets a different prior per outcome, in
                             #   data-column order. For a `restricted_times` outcome left at this scalar default,
                             #   beta_delta is automatically scaled up (alpha_delta is not) to compensate for its
                             #   much smaller effective sample size - see scenario 8 and README.md.
  # -- structure prior:  |parents| ~ Poisson(lambda_parents), at most max_parents parents (fan-in F) ----
  structure_prior = "poisson", # "poisson": statistical prior (Poisson complexity penalty + fan-in)
                             # "expert":  prior from domain knowledge given by edge_scores
                             # "expert+poisson": product of the expert prior and the Poisson penalty
  lambda_parents = 1,        # (poisson, expert+poisson) expected number of parents; 1 favours sparse networks
  max_parents = 5,           # (poisson only) fan-in restriction F; with the expert priors it is set to Inf and the
                             # edge scores restrict the parents instead
  edge_scores = NULL,        # (expert priors) k x k matrix, rows = children, columns = parents (names matched to the
                             # variables): score of the edge X_i(t-1) -> X_j(t) in [0, max_score]
                             #   0 = forbidden, max_score = mandatory, in between = prior probability score/max_score
  max_score = 5,             # (expert priors) S, the largest score
  # -- missing values: Gaussian prior N(missing_prior_mean, missing_prior_var) on every missing entry ---
  missing_prior_mean = 0,    # prior mean (0 is right for standardised data)
  missing_prior_var = 10,    # prior variance. Too small (e.g. 1) measurably
                             # under-covers (~85% instead of 95% in simulation, regardless of sample size);
                             # too large (Inf, a flat prior) occasionally lets a weakly
                             # identified entry diverge. 10 reaches ~94-95% coverage while keeping divergence
                             # in check; widen it (e.g. 100) if divergence still shows up on your data.
  init_min_obs = 5,          # initial imputation: mean of the variable at the same time point if it has at
                             # least this many observations, otherwise the overall mean of the variable
  # -- data ---------------------------------------------------------------------------------------
  self_loop = FALSE,         # allow x_i(t-1) as parent of x_i(t)? FALSE: k(k-1) candidate edges
  standardize = TRUE         # standardise every variable before learning (recommended with the N(0,1) missing prior)
)

# Only LUME_NH (non-homogeneous DBN with outcome-specific changepoints):
hyper_nh <- list(
  coupling = "global",       # "global": segment coefficients share an outcome-specific global mean vector mu,
                             #           proposed jointly with parent/changepoint moves (globally coupled NH-DBN)
                             # "none":   uncoupled NH-DBN, mu fixed to the zero vector
  rho = NULL,                # success probability of the Geometric prior on distances between changepoints;
                             # NULL = 1/(T-1); smaller values favour fewer changepoints
  max_changepoints = 10,     # upper bound C on the number of changepoints of each outcome
  mu_prior_mean = 0,         # global mean vector mu ~ N(mu_prior_mean, mu_prior_var * I)  (coupling = "global")
  mu_prior_var = 1,
  resample_mu_every_iteration = TRUE  # additionally resample mu (Gibbs) every iteration, given the current
                             #   structure, instead of only when a parent-set/changepoint move is ACCEPTED (the
                             #   basic schedule, FALSE): once structure has converged and proposals are mostly
                             #   rejected, FALSE lets mu stop mixing almost entirely. Purely a mixing aid, does
                             #   not change what the chain targets.
)

# Only LUME_GH (group-heterogeneous DBN):
hyper_gh <- list(
  lambda_groups = 0.1,       # G ~ Poisson(lambda_groups) truncated to G >= 1; small values discourage many groups
  prior_replicate = NULL,    # positive integer; NULL = number of fitted variables. The allocation vector is shared
                             #   by every regression, so a single evaluation of its prior (LogGroupAllocationPrior)
                             #   is easily outweighed once many regressions share it; this replicates that prior
                             #   (safe to do as a whole here - it depends only on group sizes) that many times to
                             #   restore balance. Set to 1 to recover the untempered prior.
  init_allocation = "separate",  # initial allocation: "separate" = every sample its own group,
                             # "single" = one group, "random" = random into about sqrt(N) groups
  mu_prior_mean = 0,         # global mean vector mu ~ N(mu_prior_mean, mu_prior_var * I) shared by the groups
  mu_prior_var = 1,
  resample_mu_every_iteration = TRUE  # as above; GH's group-allocation step already redraws mu once per block
                             #   regardless (collapsed Gibbs), so FALSE here means "once per block", not "never"
)

# Only LUME_GH_static (groups defined by static variables observed before the time series).
# Also takes the shared arguments above, lambda_groups, prior_replicate and init_allocation (discrete case) and
# mu_prior_* of hyper_gh (prior_replicate also applies to the continuous case, via this file's own entry below).
hyper_static <- list(
  # -- data ---------------------------------------------------------------------------------------
  # static: data.frame with one row per sample: the sample id column (same name as sample_id) + static variables.
  #         Static variables must be complete. It is passed as the second argument of LUME_GH_static (see below).
  # static_variables: columns of `static` used for grouping.
  # static_type: "discrete"   one or more categorical variables; every observed combination of levels (profile) is
  #                           assigned to a group, i.e. all samples with the same profile share a group
  #              "continuous" exactly one numeric variable; thresholds at observed values cut it into intervals
  # -- continuous case: prior on the set of thresholds (up to max_thresholds) --------------------------
  threshold_prior = "exponential",  # "exponential": Poisson process of rate lambda_threshold on [L, U], discretised on
                             #   the observed values; a threshold before a large gap is a priori more probable
                             # "geometric": only the order of the observed values matters, every candidate has the
                             #   same inclusion probability rho_threshold (as for changepoint sets)
                             # "exponential+poisson": the exponential prior above, ADDITIONALLY penalised by a
                             #   Poisson(lambda_count) prior on the total number of thresholds. The plain priors give
                             #   roughly the same marginal cost to every extra threshold regardless of how many are
                             #   already present, which on real (irregularly spaced) data can let the number of
                             #   groups drift towards max_thresholds; this option makes the penalty steeper the more
                             #   thresholds already exist, without a hard cutoff
  lambda_threshold = NULL,   # (exponential, exponential+poisson) rate per unit of the static variable; NULL = 1/(U-L)
                             #   (one expected threshold over the domain); larger values = more groups
  lambda_count = 1,          # (exponential+poisson only) rate of the additional count penalty; one additional
                             #   expected threshold beyond what the gap-based term alone gives. Lower to discourage
                             #   many groups more strongly (e.g. 0.3 noticeably curbs over-fragmentation)
  rho_threshold = NULL,      # (geometric) inclusion probability of each candidate; NULL = 1 / number of candidates
  threshold_bounds = NULL,   # c(L, U); NULL = minimum and maximum of the training values. Only observed values in
                             #   [L, U) are candidate thresholds (a threshold at z separates Z <= z from Z > z)
  max_thresholds = 10,       # maximum number of thresholds (groups - 1)
  min_group_size = 5,        # minimum number of samples per group; partitions with a smaller group have prior probability
                             #   zero (protects against samples with extreme values being cut off alone)
  prior_replicate = NULL     # positive integer; NULL = number of fitted variables. The threshold set is shared by every
                             #   regression, so a single evaluation of the prior is easily outweighed once many regressions
                             #   vote on it; this replicates the COUNT-based part of the prior (geometric's flat cost, or
                             #   exponential+poisson's Poisson term) that many times to restore balance. It is a no-op
                             #   (warns if set explicitly) under plain "exponential", whose gap-based log-odds are not a
                             #   pure count penalty - replicating them was tried and made over-fragmentation worse, not better
  # (discrete case: lambda_groups and init_allocation of hyper_gh apply, with the number of profiles in the role of N)
)

# LUME_DBN / LUME_NH / LUME_GH / LUME_GH_static all accept `ordinal`: a named list, one
# entry per ordinal column of `data`, giving its levels from smallest to largest, e.g.:
#   ordinal = list(pain_score = c("none", "mild", "moderate", "severe"))
# Every ordinal variable is learned as a latent continuous (Gaussian) variable, exactly like any other
# variable in the network, except that its exact value is never observed: an entry with an observed level is
# only known to lie between the (current) largest latent value of the level below and the smallest of the
# level above, resampled from that truncated range at every imputation step and re-standardised to mean 0 /
# variance 1 afterwards (the latent scale is otherwise unidentified). A missing entry (no level observed at
# all) is unconstrained, exactly like a missing continuous value. No other hyperparameter is needed.

# Posterior summaries and diagnostics
burn_in <- 0.5               # RetainedIterations / summaries: share of the chain (0-1) or number of iterations discarded
thin <- 5                    # keep every thin-th sample after burn-in
edge_threshold <- 0.5        # inclusion probability from which an edge is counted as present (precision / recall)
credible_level <- 0.95       # level of the credible intervals of the imputed values
psrf_threshold <- 1.1        # an edge has converged when its PSRF is below this value
psrf_every <- 100            # PSRF is evaluated every psrf_every iterations
n_chains <- 3                # independent chains for the convergence check (5 or more for real analyses)

# =============================================================================================
# Evaluation helper
# =============================================================================================
# The models are fitted on standardised data, so the true values are put on the same scale
# (mean and sd of the observed entries) before checking the imputations.
# `exclude`: variables to leave out of the imputed-value coverage check (e.g. an ordinal variable, whose
# latent scale cannot be compared to its raw observed levels this way - see scenario 7 for how to compare it).
report <- function(title, fit, truth, data_true, data_obs, exclude = character(0)) {
  for (v in setdiff(fit$variables, exclude)) data_true[[v]] <- (data_true[[v]] - mean(data_obs[[v]], na.rm = TRUE)) / sd(data_obs[[v]], na.rm = TRUE)
  probs <- EdgeInclusionProbabilities(fit, burn_in = burn_in, thin = thin)
  cat("\n", title, "\n", strrep("-", nchar(title)), "\n", sep = "")
  cat("AUC-PR of the edge inclusion probabilities:", round(EdgeAUCPR(truth$adjacency, probs), 3), "\n")
  print(EdgePrecisionRecall(truth$adjacency, probs, threshold = edge_threshold))
  if (!is.null(fit$missing) && !all(fit$missing$entries$variable %in% exclude)) {
    keep <- !fit$missing$entries$variable %in% exclude
    fit_sub <- fit; fit_sub$missing <- list(entries = fit$missing$entries[keep, ], samples = fit$missing$samples[, keep, drop = FALSE])
    cov <- MissingValueCoverage(fit_sub, data_true, burn_in = burn_in, level = credible_level)
    cat(round(100 * credible_level), "% interval coverage of imputed values:", round(cov$coverage, 3), " RMSE:", round(cov$rmse, 3), "\n")
  }
  probs
}

# =============================================================================================
# Scenario 1: homogeneous DBN
# =============================================================================================
model <- HomogeneousDBN(k = 10, max_parents = 5, coef_range = c(0.3, 0.8), noise_var = 1)
sim <- SimulateData(model, N = 50, T = 10)
data <- ApplyMCARMissingness(sim$data, miss_rate)
fit_dbn <- do.call(LUME_DBN, c(list(data = data), hyper_common))
probs <- report("Homogeneous DBN (LUME_DBN)", fit_dbn, sim$truth, sim$data, data)
SavePlot(file.path(out_dir, "dbn_network.png"), width = 7, height = 6); print(PlotTransitionNetwork(probs, threshold = edge_threshold)); dev.off()

# =============================================================================================
# Scenario 2: non-homogeneous DBN with one changepoint
# =============================================================================================
model <- NonHomogeneousDBN(k = 5, changepoints = EquallySpacedChangepoints(T = 60, n_changepoints = 1),
                           epsilon = 0.8, max_parents = 2, noise_var = 1, normalise = FALSE)
sim <- SimulateData(model, N = 10, T = 60)
data <- ApplyMCARMissingness(sim$data, miss_rate)
fit_nh <- do.call(LUME_NH, c(list(data = data), hyper_common, hyper_nh))
probs <- report("Non-homogeneous DBN (LUME_NH)", fit_nh, sim$truth, sim$data, data)
cat("True changepoint:", sim$truth$changepoints, "\n")
child <- which.max(rowSums(sim$truth$adjacency))
cp <- ChangepointProbabilities(fit_nh, child, burn_in = burn_in, thin = thin)
cat("Most probable changepoint of", fit_nh$variables[child], ":", names(which.max(cp)), "(prob", round(max(cp), 2), ")\n")
SavePlot(file.path(out_dir, "nh_network.png"), width = 7, height = 6); print(PlotTransitionNetwork(probs, threshold = edge_threshold)); dev.off()
SavePlot(file.path(out_dir, "nh_changepoints.png"), width = 7, height = 4); PlotChangepointProbabilities(fit_nh, fit_nh$variables[child], burn_in = burn_in, thin = thin); dev.off()
SavePlot(file.path(out_dir, "nh_coefficients.png"), width = 9, height = 4)
PlotCoefficientPosteriors(fit_nh, fit_nh$variables[child], burn_in = burn_in, thin = thin); dev.off()
# CoefficientSamplesByScenario()/PlotCoefficientPosteriorsByScenario(): when the chain visits a handful of
# distinct, recurring changepoint sets (rather than one dominant one), CoefficientSamples() above would pool
# any of them that happen to share the same NUMBER of segments; this instead splits by the EXACT changepoint
# set. One separate plot per scenario (selected via `scenario = i`), each with its own file, ranked by
# posterior probability - a shared file per outcome would get cramped once there are more than a couple.
scen <- CoefficientSamplesByScenario(fit_nh, fit_nh$variables[child], burn_in = burn_in, thin = thin)
cat("Changepoint scenarios for", fit_nh$variables[child], ":\n")
for (s in scen) cat(sprintf("  %s (probability %.2f, %d iterations)\n", s$configuration, s$probability, s$n_iterations))
for (i in seq_along(scen)) {
  SavePlot(file.path(out_dir, sprintf("nh_coefficients_scenario_%d.png", i)), width = 9, height = 5)
  PlotCoefficientPosteriorsByScenario(fit_nh, fit_nh$variables[child], burn_in = burn_in, thin = thin, ncols = 3, scenario = i)
  dev.off()
}

# =============================================================================================
# Scenario 3: group-heterogeneous DBN with three groups
# =============================================================================================
model <- GroupHeterogeneousDBN(k = 5, n_groups = 3, epsilon = 1, max_parents = 2, noise_var = 1, normalise = TRUE)
sim <- SimulateData(model, N = 45, T = 8, dirichlet_alpha = 10)
data <- ApplyMCARMissingness(sim$data, miss_rate)
fit_gh <- do.call(LUME_GH, c(list(data = data), hyper_common, hyper_gh))
probs <- report("Group-heterogeneous DBN (LUME_GH)", fit_gh, sim$truth, sim$data, data)
final <- fit_gh$allocation[fit_gh$epochs, ]
cat("Groups found:", max(final), "(true:", model$n_groups, "); adjusted Rand index of final allocation:",
    round(AdjustedRandIndex(final, sim$truth$allocation), 3), "\n")
SavePlot(file.path(out_dir, "gh_network.png"), width = 7, height = 5); print(PlotTransitionNetwork(probs, threshold = edge_threshold)); dev.off()
SavePlot(file.path(out_dir, "gh_groups.png"), width = 9, height = 4.5); PlotGroupSummary(fit_gh, burn_in = burn_in, thin = thin); dev.off()

# =============================================================================================
# Scenario 4: expert-informed structural prior, here on the homogeneous DBN
# =============================================================================================
# Scores from clinical knowledge: 5 = mandatory edge, 0 = forbidden edge, 1..4 = uncertain (prior probability
# score / 5). Here we mimic an expert who is fairly sure about the true edges (score 4), pins one of them
# (score 5), rules out one non-existing edge (score 0) and is doubtful about the rest (score 1).
model <- HomogeneousDBN(k = 6, max_parents = 3)
sim <- SimulateData(model, N = 20, T = 10)
data <- ApplyMCARMissingness(sim$data, miss_rate)
scores <- ifelse(sim$truth$adjacency == 1, 4, 1)
scores[which(sim$truth$adjacency == 1)[1]] <- 5
scores[which(sim$truth$adjacency == 0 & row(scores) != col(scores))[1]] <- 0
diag(scores) <- 0                                  # self-loops are not candidates (self_loop = FALSE)
# max_parents is removed from the list because it is not used with an expert prior.
hyper_expert <- modifyList(hyper_common, list(structure_prior = "expert", edge_scores = scores, max_score = 5, max_parents = NULL))
fit_exp <- do.call(LUME_DBN, c(list(data = data), hyper_expert))
probs <- report("Homogeneous DBN with expert structure prior (LUME_DBN)", fit_exp, sim$truth, sim$data, data)
fit_poi <- do.call(LUME_DBN, c(list(data = data), hyper_common))
cat("AUC-PR with the Poisson prior on the same data:",
    round(EdgeAUCPR(sim$truth$adjacency, EdgeInclusionProbabilities(fit_poi, burn_in = burn_in, thin = thin)), 3), "\n")
# Mandatory edges (score == max_score) are drawn thicker; forbidden edges have probability 0 and are not drawn.
SavePlot(file.path(out_dir, "dbn_expert_network.png"), width = 7, height = 5)
print(PlotTransitionNetwork(probs, threshold = edge_threshold, edge_scores = scores, max_score = 5)); dev.off()

# =============================================================================================
# Scenario 5: groups defined by a CONTINUOUS static variable, e.g. gestational age
# =============================================================================================
# SimulateStaticGrouping(N, type, n_groups, range, digits, thresholds, n_levels, name): draws the static variable
#   (continuous: uniform on `range` rounded to `digits`, groups cut by `thresholds`; discrete: factor with n_levels
#   levels mapped to the groups) and returns the static data.frame and the implied allocation, which is passed to
#   SimulateData so that data and static variable agree.
grp <- SimulateStaticGrouping(N = 100, type = "continuous", n_groups = 3, range = c(24, 32), digits = 1, name = "gest_age")
model <- GroupHeterogeneousDBN(k = 5, n_groups = 3, epsilon = 1, max_parents = 2)
sim <- SimulateData(model, N = 100, T = 8, allocation = grp$allocation)
data <- ApplyMCARMissingness(sim$data, miss_rate)
# Note: a single chain can occasionally settle in a local mode of the grouping (e.g. one extra group); with the seed
# used here this happens (adjusted Rand index below 1). In practice run several chains with RunChains() and check
# the convergence (ComputePSRF) before interpreting the groups.
fit_gs <- do.call(LUME_GH_static, c(list(data = data, static = grp$static, static_variables = "gest_age",
                                         static_type = "continuous"),
                                    hyper_common, hyper_gh["resample_mu_every_iteration"],
                                    hyper_static[c("threshold_prior", "lambda_threshold", "lambda_count", "rho_threshold",
                                                   "threshold_bounds", "max_thresholds", "min_group_size", "prior_replicate")]))
probs <- report("GH-DBN with continuous static grouping (LUME_GH_static)", fit_gs, sim$truth, sim$data, data)
cat("True thresholds:", round(grp$thresholds, 2), "\n")
print(head(ThresholdProbabilities(fit_gs, burn_in, thin)[order(-ThresholdProbabilities(fit_gs, burn_in, thin)$probability), ], 10))
cat("Adjusted Rand index of the final grouping:", round(AdjustedRandIndex(fit_gs$allocation[fit_gs$epochs, ], sim$truth$allocation), 3), "\n")
# Groups of new patients from their static value (one column per iteration; here the last one):
cat("Group of new patients with gest_age 24.5, 28, 31.5:", AssignStaticGroups(fit_gs, c(24.5, 28, 31.5), fit_gs$epochs), "\n")
SavePlot(file.path(out_dir, "static_thresholds.png"), width = 7, height = 4)
PlotThresholdProbabilities(fit_gs, burn_in, thin, true_thresholds = grp$thresholds); dev.off()

# =============================================================================================
# Scenario 6: groups defined by DISCRETE static variables (profiles)
# =============================================================================================
grp <- SimulateStaticGrouping(N = 60, type = "discrete", n_groups = 3, n_levels = 6, name = "profile")
sim <- SimulateData(GroupHeterogeneousDBN(k = 5, n_groups = 3, epsilon = 1, max_parents = 2), N = 60, T = 8, allocation = grp$allocation)
data <- ApplyMCARMissingness(sim$data, miss_rate)
fit_gd <- do.call(LUME_GH_static, c(list(data = data, static = grp$static, static_variables = "profile",
                                         static_type = "discrete"),
                                    hyper_common, hyper_gh[c("lambda_groups", "prior_replicate", "init_allocation", "resample_mu_every_iteration")]))
probs <- report("GH-DBN with discrete static grouping (LUME_GH_static)", fit_gd, sim$truth, sim$data, data)
last <- fit_gd$allocation[fit_gd$epochs, ]
cat("Groups found (final iteration):", max(last), "(true: 3); adjusted Rand index:", round(AdjustedRandIndex(last, sim$truth$allocation), 3), "\n")
# ProfileGroupSummary() gives a fuller picture than one iteration's raw labels, which are not even identified
# across iterations (label switching): the number of groups over the retained iterations, and, per profile,
# how often it ends up in the SAME group as every other profile (a well-defined, label-switching-free question).
ps <- ProfileGroupSummary(fit_gd, burn_in, thin)
cat("Posterior distribution of the number of groups:\n"); print(table(ps$n_groups))
cat("Samples per profile:\n"); print(ps$profile_sizes)
cat("Profile x profile posterior co-allocation probability (rounded):\n")
print(round(ps$co_allocation, 2))
SavePlot(file.path(out_dir, "static_discrete_groups.png"), width = 8, height = 4.5); PlotProfileGroupSummary(fit_gd, burn_in, thin); dev.off()

# =============================================================================================
# Scenario 7: an ORDINAL outcome - one variable is only observed on an ordinal scale
# =============================================================================================
# DiscretizeOrdinal(x, labels) cuts a numeric vector at its quantiles into length(labels) roughly balanced
# levels - used here to turn one variable of a simulated (fully continuous) DBN into an ordinal variable, so
# the true underlying continuous values are known and can be compared against what LUME_DBN recovers.
model <- HomogeneousDBN(k = 10, max_parents = 5, coef_range = c(0.3, 0.8))
sim <- SimulateData(model, N = 50, T = 10)
truth_x1 <- LongToDataArray(sim$data)$D[, , 1]          # keep the true values of X_1 for comparison
labels <- c("low", "medium-low", "medium-high", "high")
data <- sim$data
data$X_1 <- DiscretizeOrdinal(data$X_1, labels)         # overwritten IN PLACE: keeps the column's name and
                                                         # position, so `truth$adjacency` and the fit's edge
                                                         # matrix stay aligned (both are compared by position,
                                                         # not by name, throughout this package)
data <- ApplyMCARMissingness(data, miss_rate)
fit_ord <- do.call(LUME_DBN, c(list(data = data, ordinal = list(X_1 = labels)), hyper_common))
probs <- report("Homogeneous DBN with one ordinal outcome (LUME_DBN)", fit_ord, sim$truth, sim$data, data, exclude = "X_1")
i <- match("X_1", fit_ord$variables)
recovered <- fit_ord$completed_data[, , i]              # X_1's final latent representation (mean 0, variance 1)
truth_std <- (truth_x1 - mean(truth_x1)) / sd(truth_x1)
cat("Correlation of the recovered latent X_1 with the true (standardised) values: Pearson",
    round(cor(as.vector(recovered), as.vector(truth_std)), 3), " Spearman",
    round(cor(as.vector(recovered), as.vector(truth_std), method = "spearman"), 3), "\n")
SavePlot(file.path(out_dir, "ordinal_network.png"), width = 7, height = 5); print(PlotTransitionNetwork(probs, threshold = edge_threshold)); dev.off()

# =============================================================================================
# Scenario 8: `restricted_times` - an outcome observed only at a few time points
# =============================================================================================
# Some outcomes (e.g. a diagnosis made once, at the end of a follow-up period) are latent for almost the whole
# observation window and genuinely observed only at one (or a few) time point(s). Learning that outcome's own
# parameters/structure/grouping from EVERY time point as usual pools the one real, anchored transition together
# with many synthetic, self-generated ones created by imputation, which dilutes its coefficients and structure
# towards the prior. `restricted_times = list(<variable> = <time value(s)>)` learns that variable's own
# parameters, structure and (for GH/GH_static) grouping contribution ONLY from the transition(s) ending at the
# given time(s); its latent entries elsewhere are still imputed normally (self-loop/parent information still
# reaches them), they just never feed back into learning. See R/models/lume_engine.R for the full rationale.
# beta_delta is left at its scalar default below (2, 0.2) for both fits; it is automatically scaled up for `y`
# in the restricted fit (its `restricted_times` outcome) to compensate for its much smaller effective sample
# size - see the alpha_delta/beta_delta note above and README.md's "Per-outcome alpha_delta/beta_delta" section.
set.seed(11)
N_r <- 400; T_r <- 13
# n_levels = n_groups: each profile IS a true group (no group-merging for the sampler to discover), so the
# comparison below isolates the effect of `restricted_times` on coefficient recovery, not on group discovery.
grp_r <- SimulateStaticGrouping(N = N_r, type = "discrete", n_groups = 3, n_levels = 3, name = "profile")
icpt_r <- c(-1.5, 0, 1.5)[grp_r$allocation]        # the outcome's true intercept differs sharply by (true) group
w1 <- matrix(NA_real_, N_r, T_r + 1); w1[, 1] <- 0
for (t in 2:(T_r + 1)) w1[, t] <- 0.3 * w1[, t - 1] + rnorm(N_r)
y <- matrix(NA_real_, N_r, T_r + 1); y[, 1] <- icpt_r
for (t in 2:(T_r + 1)) y[, t] <- icpt_r + 0.6 * y[, t - 1] + 0.7 * w1[, t - 1] + rnorm(N_r)
long_r <- expand.grid(Sample_Id = seq_len(N_r), Time = 0:T_r); long_r <- long_r[order(long_r$Sample_Id, long_r$Time), ]
long_r$w1 <- as.vector(t(w1))
long_r$y <- NA_real_
long_r$y[long_r$Time == T_r] <- y[cbind(long_r$Sample_Id[long_r$Time == T_r], T_r + 1)]   # y: latent except t = T_r
scores_r <- matrix(0L, 2, 2, dimnames = list(c("w1", "y"), c("w1", "y"))); diag(scores_r) <- 5L; scores_r["y", "w1"] <- 5L

fit_restricted <- LUME_GH_static(long_r, grp_r$static, "profile", "discrete", structure_prior = "expert", edge_scores = scores_r,
                                 self_loop = TRUE, restricted_times = list(y = T_r),
                                 epochs = 3000, imputation_period = 10, standardize = FALSE, verbose_every = 0)
fit_unrestricted <- LUME_GH_static(long_r, grp_r$static, "profile", "discrete", structure_prior = "expert", edge_scores = scores_r,
                                   self_loop = TRUE, epochs = 3000, imputation_period = 10, standardize = FALSE, verbose_every = 0)
cat("\nrestricted_times: an outcome latent except the last time point (LUME_GH_static)\n", strrep("-", 62), "\n", sep = "")
for (lf in list(list(name = "with restricted_times   ", fit = fit_restricted),
               list(name = "without restricted_times", fit = fit_unrestricted))) {
  scen <- CoefficientSamplesByScenario(lf$fit, "y", burn_in = burn_in, thin = thin, top = 1)[[1]]
  icpt_by_group <- sapply(scen$beta, function(b) mean(b[, 1]))
  cat(lf$name, ": groups", paste(scen$groups, collapse = " | "), "-> intercepts", paste(round(icpt_by_group, 2), collapse = ", "),
      " (range", round(diff(range(icpt_by_group)), 2), ", true range 3)\n")
}
SavePlot(file.path(out_dir, "restricted_times_coefficients.png"), width = 9, height = 4.5)
PlotCoefficientPosteriorsByScenario(fit_restricted, "y", burn_in = burn_in, thin = thin, ncols = 3, scenario = 1); dev.off()

# =============================================================================================
# Convergence check with several independent chains
# =============================================================================================
# RunChains(model_fun, ..., n_chains, cores, seeds): runs the learning function once per seed;
# cores > 1 runs the chains in parallel (forked processes, not available on Windows).
model <- HomogeneousDBN(k = 5, max_parents = 2)
data <- ApplyMCARMissingness(SimulateData(model, N = 30, T = 8)$data, miss_rate)
chains <- RunChains(LUME_DBN, data = data, n_chains = n_chains, cores = 1, seeds = seq_len(n_chains),
                    epochs = 1000, standardize = TRUE, verbose_every = 0)
psrf <- ComputePSRF(chains, every = psrf_every, threshold = psrf_threshold)
cat("\nShare of edges with PSRF <=", psrf_threshold, "after", tail(psrf$iteration, 1), "iterations:", tail(psrf$rate, 1), "\n")
SavePlot(file.path(out_dir, "convergence.png"), width = 6, height = 4); PlotConvergence(psrf, threshold = psrf_threshold); dev.off()
cat("\nPlots saved in", out_dir, "\n")
