# LUME-GH-static: alternative version of GH-DBNs in which the groups are defined by static
# variables observed before the temporal observation period (e.g. gestational age, birth weight, sex), so that
# groups are interpretable and new samples can be assigned to them. All groups share one network structure and
# have their own coefficients, coupled through a global mean vector as in LUME_GH. Shared arguments are
# documented in LUME_DBN and LUME_GH.
#
# static            data.frame with one row per sample: the sample identifier column (`sample_id`) and the static
#                   variables. Static variables must be complete (no NA).
# static_variables  names of the columns used for grouping.
# static_type       "discrete": one or more categorical variables; every observed combination of levels (profile)
#                   is assigned to a group, so all samples with the same profile share a group (the collapsed Gibbs
#                   update of LUME_GH is applied to profiles; `lambda_groups` and `init_allocation` as in LUME_GH,
#                   with the number of profiles in the role of N).
#                   "continuous": exactly one numeric variable; thresholds are placed at observed values and the
#                   groups are the intervals (-Inf, phi_1], (phi_1, phi_2], ..., (phi_P, Inf). Thresholds are updated
#                   by birth / death / reallocation moves, with one shared partition for all regressions. The
#                   initial state has no threshold (one group).
# threshold_prior   "exponential" (default): thresholds follow a Poisson process of rate lambda_threshold on
#                   [L, U] (independent Exponential distances), discretised on the observed values: a candidate at an
#                   observed value is included with probability 1 - exp(-lambda g), g = distance to the next observed
#                   value, so actual distances matter. "geometric": only the order matters; every candidate is
#                   included with probability rho_threshold (as the changepoint prior). "exponential+poisson": the
#                   exponential prior above, additionally penalised by a Poisson(lambda_count) prior on the TOTAL
#                   number of thresholds - unlike the plain exponential/geometric priors, whose marginal cost per
#                   extra threshold stays roughly constant, this penalty gets steeper the more thresholds are
#                   already present, which curbs the tendency (common on real, irregularly-spaced data) for the
#                   number of groups to drift towards max_thresholds, without a hard cutoff.
# lambda_threshold  rate of the exponential prior per unit of the static variable (default 1 / (U - L), i.e. one
#                   expected threshold over the domain).
# lambda_count      ("exponential+poisson" only) rate of the additional Poisson penalty on the number of
#                   thresholds; default 1 (one additional expected threshold beyond what the gap-based term alone
#                   gives). Lower it to discourage many groups more strongly.
# rho_threshold     inclusion probability of the geometric prior (default 1 / number of candidates).
# threshold_bounds  c(L, U); default: minimum and maximum of the training values. Only observed values in
#                   [L, U) are candidate thresholds.
# max_thresholds    maximum number of thresholds (groups - 1).
# min_group_size    minimum number of samples per group (continuous case): partitions with a smaller group have prior
#                   probability zero, which prevents samples with extreme static values from forming a group alone.
# prior_replicate   positive integer (default: number of fitted variables minus the number of `restricted_times`
#                   variables) tempering the grouping prior, which is shared by every fitted variable's
#                   regression while the likelihood side of the allocation/threshold update sums one marginal-
#                   likelihood term per regression - a single evaluation of the prior is easily outweighed once
#                   many regressions share it, unlike the per-regression parent-set and changepoint priors. A
#                   `restricted_times` variable contributes far less pooled evidence than a fully-observed one,
#                   so it is excluded from the default count to avoid over-tempering. Set to 1 to recover the
#                   untempered prior. The effect differs by static_type:
#                     "discrete": the profile allocation prior (LogGroupAllocationPrior, as in LUME_GH) depends
#                       only on the group sizes, with no per-unit or data-dependent term, so it is always safe to
#                       replicate as a whole.
#                     "continuous": only the part of the threshold-set prior that is a genuine, sign-stable penalty
#                       on the NUMBER of thresholds is replicated - "geometric"'s flat per-candidate cost, or
#                       "exponential+poisson"'s Poisson(lambda_count) term. It has NO effect under plain
#                       "exponential" (warns if set explicitly): its gap-based log-odds are candidate-specific and
#                       can be positive behind a large gap, so replicating them sharpens whichever placement the
#                       data already favours instead of penalising the count.
# ordinal           see LUME_DBN. An ordinal outcome's group-specific coefficients are learned normally, on its
#                   latent continuous scale; static grouping variables themselves are not affected by this argument.
# restricted_times  named list, e.g. list(BPD = 13): variables whose own parameter/structure learning, and own
#                   contribution to the shared group-allocation/threshold decision, should draw only on the
#                   transition(s) ending at the given time value(s), not the full series - see
#                   R/models/lume_engine.R for the full rationale and semantics.
# fixed_structure   NULL (default, learn the network structure as usual), or a k x k 0/1 (or logical) matrix in
#                   the same convention as edge_scores (rows = children, columns = parents, diagonal = self-loop)
#                   imposing every outcome's parent set exactly - the parent-set MH step is skipped entirely for
#                   the whole run. All-or-nothing: specifies every outcome, not a subset. Regression parameters
#                   still update normally, conditional on the fixed parent sets. Typical use: derive a consensus
#                   structure by model-averaging several fits (e.g. threshold EdgeInclusionProbabilities() > 0.5)
#                   and retrain with it imposed, for cleanly interpretable parameters. Must be consistent with
#                   edge_scores' mandatory/forbidden edges when structure_prior uses expert scores.
# fixed_thresholds  NULL (default, learn the threshold set as usual), or a numeric vector of threshold VALUES on
#                   the static variable's own scale (not candidate positions), e.g. c(27, 31) - the threshold-set
#                   MH step is skipped entirely for the whole run, every patient's group is fixed from the start.
#                   Group-specific parameters still resample normally every block, conditional on that fixed
#                   partition. Continuous grouping only (static_type = "continuous"). Each value must be one of
#                   the observed values of the static variable and satisfy min_group_size, like any other
#                   candidate threshold. See R/models/lume_engine.R for the full rationale and semantics.
# variable_bounds   named list, e.g. list(FiO2 = c(0.21, 1), pH = c(6.5, NA)): plausible clinical range
#                   c(lower, upper) of continuous variables on their ORIGINAL scale (NA or +-Inf = open on that
#                   side). Missing values of a bounded variable are sampled from its Gaussian full conditional
#                   truncated to the range (mapped through `standardize`), so imputed values never leave it.
#                   Observed values are not altered (a warning counts any outside the range). Ordinal
#                   variables are not allowed (their levels already constrain them).
# uniform_sample_selection, labelled_allocation_prior  see LUME_GH; they act on the allocation move of
#                   discrete static variables only (no effect with static_type = "continuous").
LUME_GH_static <- function(data, static, static_variables, static_type = c("discrete", "continuous"),
                           sample_id = "Sample_Id", time_id = "Time",
                           epochs = 1000, imputation_period = 10,
                           a_sigma = 0.01, b_sigma = 0.01, alpha_delta = 2, beta_delta = 0.2,
                           structure_prior = c("poisson", "expert", "expert+poisson"), edge_scores = NULL, max_score = 5,
                           lambda_parents = 1, max_parents = 5, lambda_groups = 0.1,
                           threshold_prior = c("exponential", "geometric", "exponential+poisson"),
                           lambda_threshold = NULL, lambda_count = 1,
                           rho_threshold = NULL, threshold_bounds = NULL, max_thresholds = 10, min_group_size = 5,
                           prior_replicate = NULL,
                           mu_prior_mean = 0, mu_prior_var = 1, resample_mu_every_iteration = TRUE,
                           missing_prior_mean = 0, missing_prior_var = 10, ordinal = NULL,
                           init_allocation = c("separate", "single", "random"),
                           self_loop = FALSE, standardize = FALSE, init_min_obs = 5,
                           verbose_every = 1000, restricted_times = NULL,
                           fixed_structure = NULL, fixed_thresholds = NULL,
                           variable_bounds = NULL,
                           uniform_sample_selection = FALSE, labelled_allocation_prior = FALSE) {
  static_type <- match.arg(static_type)
  threshold_prior <- match.arg(threshold_prior)
  init_allocation <- match.arg(init_allocation)
  structure_prior <- match.arg(structure_prior)
  if (structure_prior != "poisson") {
    if (!missing(max_parents)) warning("`max_parents` is ignored with an expert prior (set to Inf); use the edge scores to restrict parents.")
    max_parents <- Inf
  }
  p <- length(setdiff(names(data), c(sample_id, time_id))) + 1L
  explicit_replicate <- !is.null(prior_replicate)
  if (!explicit_replicate) {
    prior_replicate <- max(1L, p - 1L - length(restricted_times))
  } else if (!(is.numeric(prior_replicate) && length(prior_replicate) == 1L &&
               prior_replicate == round(prior_replicate) && prior_replicate >= 1)) {
    stop("`prior_replicate` must be a single positive integer.")
  }
  prior_replicate <- as.integer(prior_replicate)
  if (explicit_replicate && static_type == "continuous" && threshold_prior == "exponential") {
    warning("`prior_replicate` has no effect with threshold_prior = \"exponential\": its gap-based log-odds are ",
            "candidate-specific and not a count penalty, so replicating them does not reliably curb the number ",
            "of thresholds. Use \"geometric\" or \"exponential+poisson\" instead.")
  }
  ValidateDeltaPrior(alpha_delta, "alpha_delta", p - 1L); ValidateDeltaPrior(beta_delta, "beta_delta", p - 1L)
  ctx <- list(a_sigma = a_sigma, b_sigma = b_sigma, alpha_delta = alpha_delta, beta_delta = beta_delta,
              structure_prior = structure_prior, edge_scores = edge_scores, max_score = max_score,
              lambda_parents = lambda_parents, max_parents = max_parents, self_loop = self_loop,
              lambda_groups = lambda_groups, prior_replicate = prior_replicate, coupling = TRUE,
              mu_prior_mean = rep(mu_prior_mean, p), mu_prior_cov = diag(mu_prior_var, p),
              resample_mu_every_iteration = resample_mu_every_iteration,
              missing_prior_mean = missing_prior_mean, missing_prior_var = missing_prior_var,
              uniform_sample_selection = isTRUE(uniform_sample_selection),
              labelled_allocation_prior = isTRUE(labelled_allocation_prior))
  spec <- list(static = static, variables = static_variables, type = static_type, sample_id = sample_id,
               bounds = threshold_bounds, threshold_prior = threshold_prior, lambda_threshold = lambda_threshold,
               lambda_count = lambda_count, prior_replicate = prior_replicate,
               rho_threshold = rho_threshold, max_thresholds = max_thresholds, min_group_size = min_group_size)
  RunLUME("GH", data, sample_id, time_id, epochs, imputation_period, ctx,
          standardize, init_min_obs, init_allocation = init_allocation, verbose_every = verbose_every, static = spec,
          ordinal = ordinal, restricted_times = restricted_times,
          fixed_structure = fixed_structure, fixed_thresholds = fixed_thresholds,
          variable_bounds = variable_bounds)
}
