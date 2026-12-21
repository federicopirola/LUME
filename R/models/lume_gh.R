# LUME-GH: group-heterogeneous DBN, a finite mixture of DBNs with a common
# structure and group-specific coefficients, learned from incomplete data. Shared arguments are
# documented in LUME_DBN. Coefficients of all groups are centred on an outcome-specific global mean
# vector mu ~ N(mu_prior_mean, mu_prior_var I).
#
# lambda_groups     rate of the (positive) Poisson prior on the number of groups G.
# prior_replicate   positive integer, default: number of fitted variables minus the number of `restricted_times`
#                   variables. The allocation vector is a single parameter shared by every outcome regression,
#                   so a collapsed-Gibbs reassignment's likelihood side sums one marginal-likelihood term per
#                   regression while the group allocation prior (LogGroupAllocationPrior) is evaluated once -
#                   easily outweighed once many regressions share it, unlike the per-regression parent-set/
#                   changepoint priors. `prior_replicate` tempers this by evaluating the prior `prior_replicate`
#                   times; unlike the continuous static-grouping threshold prior, LogGroupAllocationPrior
#                   depends only on the group sizes (no per-unit or data-dependent term), so it is always safe
#                   to replicate as a whole. A `restricted_times` variable contributes far less pooled evidence
#                   than a fully-observed one, so it is excluded from the default count to avoid over-tempering.
#                   Set to 1 to recover the untempered prior.
# restricted_times  named list, e.g. list(BPD = 13): variables whose own parameter/structure learning, and own
#                   contribution to the shared group-allocation decision, should draw only on the transition(s)
#                   ending at the given time value(s), not the full series - see R/models/lume_engine.R for the
#                   full rationale and semantics.
# init_allocation   "separate": every sample in its own group (default), "single": one group,
#                   "random": random allocation into about sqrt(N) groups.
# ordinal           see LUME_DBN.
# uniform_sample_selection  FALSE (default): the sample to be reassigned is drawn by picking a group uniformly
#                   and then one of its members. That choice depends on the current allocation, which the reassignment
#                   probabilities do not correct for, so the move does not leave the posterior exactly invariant.
#                   TRUE: the sample is drawn uniformly among all samples, which gives an exact Gibbs update.
# labelled_allocation_prior  FALSE (default): p(v | G) p(G) is evaluated once per partition of the samples. The
#                   formula is normalised over labelled allocation vectors, so this carries an extra 1/G! and
#                   favours fewer groups than G ~ Poisson(lambda_groups). TRUE: multiply by the G! labellings of a
#                   partition, so that the prior on G is the stated truncated Poisson.
# The allocation vector is updated imputation_period times after every imputation step; every such update
# already resamples mu unconditionally (Gibbs, not MH), so mu never fully freezes here even without the option
# below - but only once per block, after all imputation_period parameter-update iterations of that block have
# already used whatever mu was left over from the PREVIOUS block.
# resample_mu_every_iteration  TRUE (default): additionally resample mu (Gibbs, given the current, possibly
#                   unchanged, parent set) after every parent-set update, i.e. every iteration rather than only
#                   once per block. Strictly a mixing improvement (an extra valid Gibbs step); set FALSE for the
#                   coarser, block-level-only refresh described above.
# variable_bounds   named list, e.g. list(FiO2 = c(0.21, 1), pH = c(6.5, NA)): plausible clinical range
#                   c(lower, upper) of continuous variables on their ORIGINAL scale (NA or +-Inf = open on that
#                   side). Missing values of a bounded variable are sampled from its Gaussian full conditional
#                   truncated to the range (mapped through `standardize`), so imputed values never leave it.
#                   Observed values are not altered (a warning counts any outside the range). Ordinal
#                   variables are not allowed (their levels already constrain them).
LUME_GH <- function(data, sample_id = "Sample_Id", time_id = "Time",
                    epochs = 1000, imputation_period = 10,
                    a_sigma = 0.01, b_sigma = 0.01, alpha_delta = 2, beta_delta = 0.2,
                    structure_prior = c("poisson", "expert", "expert+poisson"), edge_scores = NULL, max_score = 5,
                    lambda_parents = 1, max_parents = 5, lambda_groups = 0.1, prior_replicate = NULL,
                    mu_prior_mean = 0, mu_prior_var = 1, resample_mu_every_iteration = TRUE,
                    missing_prior_mean = 0, missing_prior_var = 10, ordinal = NULL,
                    init_allocation = c("separate", "single", "random"),
                    self_loop = FALSE, standardize = FALSE, init_min_obs = 5,
                    verbose_every = 1000, restricted_times = NULL,
                    variable_bounds = NULL,
                    uniform_sample_selection = FALSE, labelled_allocation_prior = FALSE) {
  init_allocation <- match.arg(init_allocation)
  p <- length(setdiff(names(data), c(sample_id, time_id))) + 1L
  structure_prior <- match.arg(structure_prior)
  if (structure_prior != "poisson") {
    if (!missing(max_parents)) warning("`max_parents` is ignored with an expert prior (set to Inf); use the edge scores to restrict parents.")
    max_parents <- Inf
  }
  if (is.null(prior_replicate)) {
    prior_replicate <- max(1L, p - 1L - length(restricted_times))
  } else if (!(is.numeric(prior_replicate) && length(prior_replicate) == 1L &&
               prior_replicate == round(prior_replicate) && prior_replicate >= 1)) {
    stop("`prior_replicate` must be a single positive integer.")
  }
  prior_replicate <- as.integer(prior_replicate)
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
  RunLUME("GH", data, sample_id, time_id, epochs, imputation_period, ctx,
          standardize, init_min_obs, init_allocation = init_allocation, verbose_every = verbose_every, ordinal = ordinal,
          restricted_times = restricted_times, variable_bounds = variable_bounds)
}
