# LUME-DBN: homogeneous DBN learned from incomplete data.
# One set of regression coefficients per outcome, shared by all samples and all time points.
#
# data              long data.frame with columns sample_id, time_id (0, 1, ..., T) and one column per variable;
#                   missing values are NA.
# epochs            number of MCMC iterations E (a multiple of imputation_period).
# imputation_period E_M: missing values are updated every E_M iterations.
# a_sigma, b_sigma  Inverse-Gamma prior of the noise variance sigma2.
# alpha_delta, beta_delta  Inverse-Gamma prior of delta2 (dispersion of the coefficients: beta ~ N(0, sigma2 delta2 I)).
#                   Each is either a single value (applied to every outcome) or a numeric vector of length k
#                   (number of fitted variables), one value per outcome IN DATA-COLUMN ORDER (matches
#                   `fit$variables`) - lets you set a different prior per regression. For a `restricted_times`
#                   outcome left at its (scalar) default, `beta_delta` is automatically scaled up by
#                   1/(fraction of the time series actually observed for it) - it has far less real evidence
#                   than a fully-observed outcome, so leaving the same prior unscaled would let it dominate the
#                   posterior; explicitly passing a length-k vector overrides this for every outcome, including
#                   restricted ones. See R/models/lume_engine.R's ResolveDeltaPrior() for the derivation.
# structure_prior   "poisson": Poisson(lambda_parents) prior on the parent-set size plus fan-in max_parents
#                   (statistical prior);
#                   "expert": prior from domain knowledge given by `edge_scores`;
#                   "expert+poisson": product of the expert prior and the Poisson(lambda_parents) penalty.
# lambda_parents    rate of the Poisson prior on the parent-set size ("poisson" and "expert+poisson").
# max_parents       fan-in F, hard limit on the parent-set size. Used only with "poisson"; with the expert
#                   priors it is set to Inf (the restriction is expressed by the scores).
# edge_scores       (expert priors) k x k matrix of scores in [0, max_score]; rows = children (outcomes),
#                   columns = parents, entry [j, i] scores the edge X_i(t-1) -> X_j(t). Row / column names,
#                   if present, are matched to the variable names. 0 = forbidden edge, max_score = mandatory
#                   edge, values in between = prior inclusion probability score / max_score. Only uncertain edges
#                   are modified by the sampler, and the initial network respects forbidden and mandatory edges.
# max_score         S, the largest score (default 5); the prior probability of an edge is score / S.
# missing_prior_*   Gaussian prior N(mean, var) on each missing value. An improper flat
#                   prior (var = Inf) occasionally lets a weakly-identified entry (few or
#                   weak children, e.g. near the time boundaries) diverge to an extreme value. Too tight a
#                   prior (e.g. var = 1) fixes that but measurably under-covers: on
#                   simulated data (known truth) it reproduced the true value inside its 95% interval only
#                   ~85% of the time, essentially regardless of sample size, because the prior competes with
#                   the regression evidence rather than just guarding against divergence. var = 10 keeps the
#                   divergence guard while reaching ~94-95% coverage in the same experiments; that is the
#                   default here. Widen it (e.g. 100) if you still see occasional divergence, or set Inf to
#                   use the flat prior (only recommended on clean, well-identified data).
# ordinal           named list, one entry per ordinal column of `data`: the levels of that variable from
#                   smallest to largest, e.g. list(pain_score = c("none", "mild", "severe")).
#                   Every ordinal variable is learned as a latent continuous (Gaussian) variable whose value is
#                   only known to lie between the levels below and above it; see the "ordinal" vignette in
#                   README.md. Missing entries of an ordinal variable (NA, no level observed) are unconstrained,
#                   exactly like a missing continuous value.
# self_loop         whether x_i^{t-1} may be a parent of x_i^t.
# standardize       standardise every non-ordinal variable (zero mean, unit variance) before learning; ordinal
#                   variables are always kept standardised on their latent scale (see `ordinal`).
# init_min_obs      minimum number of observations at a time point for mean initial imputation.
# restricted_times  named list, e.g. list(BPD = 13): variables whose own parameter/structure learning should
#                   draw only on the transition(s) ending at the given time value(s), not the full series - see
#                   R/models/lume_engine.R for the rationale and semantics.
# variable_bounds   named list, e.g. list(FiO2 = c(0.21, 1), pH = c(6.5, NA)): plausible clinical range
#                   c(lower, upper) of continuous variables on their ORIGINAL scale (NA or +-Inf = open on that
#                   side). Missing values of a bounded variable are sampled from its Gaussian full conditional
#                   truncated to the range (mapped through `standardize`), so imputed values never leave it.
#                   Observed values are not altered (a warning counts any outside the range). Ordinal
#                   variables are not allowed (their levels already constrain them).
LUME_DBN <- function(data, sample_id = "Sample_Id", time_id = "Time",
                     epochs = 1000, imputation_period = 10,
                     a_sigma = 0.01, b_sigma = 0.01, alpha_delta = 2, beta_delta = 0.2,
                     structure_prior = c("poisson", "expert", "expert+poisson"), edge_scores = NULL, max_score = 5,
                     lambda_parents = 1, max_parents = 5,
                     missing_prior_mean = 0, missing_prior_var = 10, ordinal = NULL,
                     self_loop = FALSE, standardize = FALSE, init_min_obs = 5,
                     verbose_every = 1000, restricted_times = NULL,
                     variable_bounds = NULL) {
  structure_prior <- match.arg(structure_prior)
  if (structure_prior != "poisson") {
    if (!missing(max_parents)) warning("`max_parents` is ignored with an expert prior (set to Inf); use the edge scores to restrict parents.")
    max_parents <- Inf
  }
  k <- length(setdiff(names(data), c(sample_id, time_id)))
  ValidateDeltaPrior(alpha_delta, "alpha_delta", k); ValidateDeltaPrior(beta_delta, "beta_delta", k)
  ctx <- list(a_sigma = a_sigma, b_sigma = b_sigma, alpha_delta = alpha_delta, beta_delta = beta_delta,
              structure_prior = structure_prior, edge_scores = edge_scores, max_score = max_score,
              lambda_parents = lambda_parents, max_parents = max_parents, self_loop = self_loop,
              coupling = FALSE, missing_prior_mean = missing_prior_mean, missing_prior_var = missing_prior_var)
  RunLUME("DBN", data, sample_id, time_id, epochs, imputation_period, ctx,
          standardize, init_min_obs, verbose_every = verbose_every, ordinal = ordinal,
          restricted_times = restricted_times, variable_bounds = variable_bounds)
}
