# LUME-NH: non-homogeneous DBN with outcome-specific changepoints, learned from
# incomplete data. Shared arguments are documented in LUME_DBN.
#
# coupling          "global": segment-specific coefficients are centred on an outcome-specific global mean
#                   vector mu ~ N(mu_prior_mean, mu_prior_var I) that is updated jointly with the parent
#                   and changepoint sets (globally coupled NH-DBN);
#                   "none": uncoupled NH-DBN with mu fixed to the zero vector.
# rho               success probability of the Geometric prior on distances between changepoints
#                   (default 1 / (T - 1)); max_changepoints is the upper bound C on the number of changepoints.
# ordinal           see LUME_DBN; an ordinal outcome's segment-specific coefficients are learned normally, on its
#                   latent continuous scale.
# resample_mu_every_iteration  (coupling = "global" only) TRUE (default): after every parent-set / changepoint
#                   update, also resample mu from its ordinary Gibbs full conditional given the resulting
#                   (possibly unchanged) structure, before sigma2/beta/delta2 are drawn. The basic schedule
#                   only updates mu jointly with an ACCEPTED parent-set or changepoint move; once those have
#                   converged and proposals are mostly rejected, mu (and everything conditioned on it) stops
#                   mixing under the basic schedule. This is an
#                   extra valid Gibbs step; the joint proposal inside the structure moves is unchanged and still
#                   runs). Set FALSE to use the basic update schedule.
# restricted_times  named list, e.g. list(BPD = 13): variables whose own parameter/structure learning should
#                   draw only on the transition(s) ending at the given time value(s), not the full series. A
#                   restricted variable's changepoint search is skipped entirely (there is nothing to locate a
#                   changepoint from), so it keeps a single segment for the whole run - see
#                   R/models/lume_engine.R for the full rationale and semantics.
# variable_bounds   named list, e.g. list(FiO2 = c(0.21, 1), pH = c(6.5, NA)): plausible clinical range
#                   c(lower, upper) of continuous variables on their ORIGINAL scale (NA or +-Inf = open on that
#                   side). Missing values of a bounded variable are sampled from its Gaussian full conditional
#                   truncated to the range (mapped through `standardize`), so imputed values never leave it.
#                   Observed values are not altered (a warning counts any outside the range). Ordinal
#                   variables are not allowed (their levels already constrain them).
LUME_NH <- function(data, sample_id = "Sample_Id", time_id = "Time",
                    epochs = 1000, imputation_period = 10,
                    coupling = c("global", "none"),
                    a_sigma = 0.01, b_sigma = 0.01, alpha_delta = 2, beta_delta = 0.2,
                    structure_prior = c("poisson", "expert", "expert+poisson"), edge_scores = NULL, max_score = 5,
                    lambda_parents = 1, max_parents = 5,
                    rho = NULL, max_changepoints = 10,
                    mu_prior_mean = 0, mu_prior_var = 1, resample_mu_every_iteration = TRUE,
                    missing_prior_mean = 0, missing_prior_var = 10, ordinal = NULL,
                    self_loop = FALSE, standardize = FALSE, init_min_obs = 5,
                    verbose_every = 1000, restricted_times = NULL,
                    variable_bounds = NULL) {
  coupling <- match.arg(coupling)
  p <- length(setdiff(names(data), c(sample_id, time_id))) + 1L
  structure_prior <- match.arg(structure_prior)
  if (structure_prior != "poisson") {
    if (!missing(max_parents)) warning("`max_parents` is ignored with an expert prior (set to Inf); use the edge scores to restrict parents.")
    max_parents <- Inf
  }
  ValidateDeltaPrior(alpha_delta, "alpha_delta", p - 1L); ValidateDeltaPrior(beta_delta, "beta_delta", p - 1L)
  ctx <- list(a_sigma = a_sigma, b_sigma = b_sigma, alpha_delta = alpha_delta, beta_delta = beta_delta,
              structure_prior = structure_prior, edge_scores = edge_scores, max_score = max_score,
              lambda_parents = lambda_parents, max_parents = max_parents, self_loop = self_loop,
              rho = rho, max_changepoints = max_changepoints, coupling = coupling == "global",
              mu_prior_mean = rep(mu_prior_mean, p), mu_prior_cov = diag(mu_prior_var, p),
              resample_mu_every_iteration = resample_mu_every_iteration,
              missing_prior_mean = missing_prior_mean, missing_prior_var = missing_prior_var)
  RunLUME("NH", data, sample_id, time_id, epochs, imputation_period, ctx,
          standardize, init_min_obs, verbose_every = verbose_every, ordinal = ordinal,
          restricted_times = restricted_times, variable_bounds = variable_bounds)
}
