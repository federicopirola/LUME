# LUME

R code for learning dynamic Bayesian networks from incomplete longitudinal data: homogeneous (LUME-DBN),
non-homogeneous with changepoints (LUME-NH) and group-heterogeneous (LUME-GH, LUME-GH-static) models, with missing
values sampled jointly with the network.

```r
source("LUME/load_all.R")

fit <- LUME_NH(data, epochs = 20000)          # data: long data.frame (Sample_Id, Time = 0..T, variables; NA = missing)
EdgeInclusionProbabilities(fit)               # k x k matrix, rows = children, columns = parents
```

## Training functions

| Function | Model |
|---|---|
| `LUME_DBN()` | homogeneous DBN, one coefficient vector per outcome |
| `LUME_NH()`  | NH-DBN, outcome-specific changepoints; `coupling = "global"` (globally coupled) or `"none"` (uncoupled) |
| `LUME_GH()`  | GH-DBN, latent groups of samples with group-specific coefficients |
| `LUME_GH_static()` | GH-DBN whose groups are defined by static variables (discrete profiles or thresholds of one continuous variable) |

Hyperparameter defaults: a = b = 0.01 for sigma², IG(2, 0.2) for delta²/psi²,
Poisson(1) parent prior with fan-in 5, Geometric(1/(T-1)) changepoint prior with at most 10 changepoints,
Poisson(0.1) prior on the number of groups, mu ~ N(0, I), E_M = 10, N(0, 10) prior on missing values.
Arguments are documented at the top of each function (`R/models/`).

Every function returns a `lume_fit`:

```
fit$posterior[[variable]]   edges (E x k), mu (E x k+1), sigma2, delta2, beta (list of H x k+1 matrices), changepoints (list)
fit$allocation              E x N matrix of group labels (GH only)
fit$missing                 $entries (sample, time, variable) and $samples (one row per imputation step)
fit$completed_data          data array after the last imputation
```

Multiple chains: `RunChains(LUME_NH, data, epochs = 2000, n_chains = 5, cores = 5)`, then
`ComputePSRF(chains)`, `EdgeInclusionProbabilities(chains)`, `EdgeAUCPR(truth, probs)`.

## Layout

```
load_all.R                     sources everything below in dependency order
R/utils/distributions.R        log-densities and samplers (Inverse-Gamma, Poisson, Gaussian from precision)
R/data/data_preparation.R      long data.frame <-> [sample, time, variable] array, standardisation, MCAR missingness
R/data/dbn_models.R            generative DBN / NH-DBN / GH-DBN models
R/data/simulate_data.R         SimulateData(model, N, T): draws a dataset from a model
R/data/ordinal.R                ordinal variables: level parsing and order-respecting initial latent values
R/stats/sufficient_statistics.R  per-unit cross-products and their aggregation over segments/groups
R/stats/marginal_likelihood.R  collapsed marginal likelihood
R/stats/full_conditionals.R    sigma2, beta, delta2 and global-mean (mu) full conditionals
R/stats/priors.R               parent-set (Poisson), changepoint and group-allocation log priors
R/stats/static_grouping.R      static-variable grouping: profiles / candidate thresholds and their prior
R/stats/structure_prior.R      Poisson vs expert-informed structure prior, edge scores -> fixed / forbidden / uncertain edges
R/moves/parent_set_moves.R     MH update of the parent set (+ joint mu proposal)
R/moves/changepoint_moves.R    MH update of the changepoint set (+ joint mu proposal)
R/moves/threshold_moves.R      MH update of the thresholds of a continuous static grouping
R/moves/parameter_moves.R      Gibbs update of sigma2, beta, delta2 (UpdateParameters)
R/moves/group_moves.R          collapsed Gibbs update of the allocation vector
R/missing/                     initial imputation, Gibbs imputation step
R/missing/ordinal_latent_update.R  truncated-Gaussian resampling and re-standardisation of ordinal latents
R/models/lume_engine.R         shared MCMC loop;  lume_dbn.R, lume_nh.R, lume_gh.R  public functions
R/diagnostics/                 PSRF convergence, AUC-PR / precision-recall / network similarity / ARI
R/summaries/                   burn-in and thinning, edge, changepoint, group (sample- and profile-level), missing-value summaries, `prediction.R` (PredictLUME), `intervention.R` (do-interventions, Gaussian baseline, InterventionalContrast)
R/plots/plots.R                coefficient / variance / trace / changepoint / group / network / imputation plots
tests/run_tests.R              test suite (see below)
```

## Expert-informed structural prior

All three functions take `structure_prior`, a k x k `edge_scores` matrix (rows = children, columns = parents, entry
[j, i] scores the edge X_i(t-1) -> X_j(t); names are matched to the variables) and `max_score = 5`.

| `structure_prior` | Prior on the parent set of an outcome |
|---|---|
| `"poisson"` (default) | Poisson(`lambda_parents`) on the number of parents, fan-in `max_parents` |
| `"expert"` | independent Bernoulli(score / `max_score`) per edge |
| `"expert+poisson"` | product of the two (expert edge probabilities times the Poisson penalty on the parent-set size) |

Score 0 = forbidden edge, `max_score` = mandatory edge, values in between = prior inclusion probability. Only uncertain
edges are proposed by the parent-set move; the initial network contains all mandatory and no forbidden edges (uncertain
edges drawn from their prior). With an expert prior `max_parents` is set to `Inf` (a warning is issued if it was supplied):
the scores express the restriction. `PlotTransitionNetwork(..., edge_scores = )` draws mandatory edges thicker. See
`example.R` (scenario 4) and `tests/test_expert_prior.R` (exact Hastings ratio, stationary distribution, exact posterior).

## Grouping by static variables: `LUME_GH_static()`

Alternative version of GH-DBNs in which groups are interpretable because they are defined by static variables
observed before the time series. `static` is a data.frame with one row per sample (the sample id column plus the static
variables, no NA), `static_variables` the columns to use and `static_type` either

* `"discrete"`: one or more categorical variables. Every observed combination of levels (profile) is a unit and the
  collapsed Gibbs update of LUME_GH assigns profiles (not samples) to groups; `lambda_groups`, `init_allocation` as in
  LUME_GH with the number of profiles in the role of N. All samples with the same profile share a group.
* `"continuous"`: one numeric variable. Thresholds are placed at observed values (a threshold at z separates Z <= z from
  Z > z) and the groups are the resulting intervals; birth / death / reallocation moves as for changepoints, but with one
  partition shared by all regressions (the sum of the marginal likelihoods of all outcomes enters the acceptance
  ratio). Start: no threshold. `threshold_prior` is `"exponential"` (default; Poisson process of rate `lambda_threshold`,
  actual distances between observed values matter), `"geometric"` (order only, inclusion probability `rho_threshold`), or
  `"exponential+poisson"` (the exponential prior additionally multiplied by a Poisson(`lambda_count`) penalty on the total
  number of thresholds; the plain priors give roughly the same marginal cost to every extra threshold regardless of how
  many are already present, so on real, irregularly-spaced data the likelihood alone can push the count towards
  `max_thresholds` - this option makes the penalty get steeper as more thresholds accumulate, without a hard cutoff).
  `threshold_bounds = c(L, U)` (default min / max of the training values); `max_thresholds`.

`prior_replicate` (positive integer; default 1 for the allocation vector, number of fitted variables for the
threshold set): in `LUME_GH()` and `LUME_GH_static()`
(both `static_type`s) the grouping - the allocation vector `v` or the threshold set - is a single parameter
shared by every outcome regression, so a Gibbs/MH grouping update's likelihood side sums one marginal-likelihood
term per regression while the grouping prior is evaluated once - easily outweighed once many regressions share
it, unlike the per-regression parent-set / changepoint priors. `prior_replicate` restores a comparable balance
by evaluating `prior_replicate` times the part of the grouping prior that is a genuine, sign-stable penalty on
the *number* of groups/thresholds. What exactly gets replicated differs by mechanism:

* `LUME_GH()` and `LUME_GH_static(static_type = "discrete")`: the collapsed-Gibbs allocation prior
  (`LogGroupAllocationPrior`, a function of the group sizes only) is replicated as a whole - it carries no
  per-unit or data-dependent term, so this is always safe.
* `LUME_GH_static(static_type = "continuous")`: only `"geometric"`'s flat per-candidate cost or
  `"exponential+poisson"`'s Poisson(`lambda_count`) term is replicated. The plain `"exponential"` gap-based
  log-odds are deliberately left untouched - those can be positive for a candidate behind an unusually large gap,
  so replicating them sharpens whichever placement the data already favours rather than discouraging thresholds
  (confirmed empirically: it made over-fragmentation worse). Under plain `"exponential"`, `prior_replicate` is
  therefore a no-op (a warning is raised if set explicitly) - use `"geometric"` or `"exponential+poisson"` to get
  a temperable count penalty.

In practice the collapsed-Gibbs allocation update (`LUME_GH()`/discrete `LUME_GH_static()`) is already much more
resistant to spurious over-fragmentation than the continuous case's threshold birth/death moves - single-sample
reassignment rarely drifts into extra groups on noise alone even with a permissive `lambda_groups` - so
`prior_replicate` mainly restores a correct prior-to-likelihood balance there rather than visibly changing
results in typical use; see `tests/test_group_allocation.R` for the exact verification.

Helpers: `ThresholdProbabilities()` / `PlotThresholdProbabilities()` (continuous case: posterior probability of a
threshold at each candidate value); `ProfileGroupSummary()` / `PlotProfileGroupSummary()` (discrete case: posterior
number of groups, and the profile x profile posterior probability of being in the same group - the meaningful summary
here, since group *labels* are not identified across iterations, but "these two profiles were grouped together" is);
`AssignStaticGroups(fit, new_static)` (groups of new samples under each sampled grouping); `SimulateStaticGrouping()`
(static variable + matching allocation for `SimulateData(model, N, T, allocation = )`). See `example.R` scenarios 5-6
and `tests/test_static_grouping.R`.

## Ordinal variables: Gaussian-copula latent representation

`LUME_DBN`, `LUME_NH`, `LUME_GH` and `LUME_GH_static` all accept `ordinal`, a named list giving the levels
(smallest to largest) of every ordinal column of `data`:

```r
LUME_DBN(data, ordinal = list(pain_score = c("none", "mild", "moderate", "severe")))
```

Every ordinal variable is learned exactly like any other variable in the network (it can be a parent or a
child of anything), except for how it is observed: its exact value is never known, only that it lies between
the level below and the level above. An entry with an observed level is resampled at every imputation step
from its usual Gaussian full conditional (the same one used for missing values, `MissingFullConditional()`)
truncated to [current max of the level below, current min of the level above] (`ResampleOrdinalLatents()`,
in increasing level order, so the ordering is exact after every call - see the file's header for the proof);
a genuinely missing entry (no level observed at all) is unconstrained, like any missing continuous value.
After every such update, the variable's whole column (observed-level and missing entries alike) is rescaled
to mean 0 / variance 1 (`StandardizeOrdinalColumns()`), since the latent scale is otherwise unidentified.
Initial latent values are assigned once, before the first iteration, by a normal-scores (van der Waerden)
transform of each level's empirical frequency (`InitializeOrdinalLatents()`), which already respects the
order. `DiscretizeOrdinal(x, labels)` turns a numeric vector into an ordinal one at its quantiles, for
building test/example data out of a simulated continuous variable. See `example.R` (scenario 7) and
`tests/test_ordinal.R`.

## Allocation move (`LUME_GH`, `LUME_GH_static`)

The prior is `G ~ Poisson(lambda_groups)` truncated to `G >= 1`, with `p(v | G) = C(N-1, G-1)^{-1} prod_g n_g! / N!`
over labelled allocation vectors. The sample `s` to reassign is drawn by picking a group uniformly and then one of
its members. With `G` the number of groups after removing `s`, the candidate weights are

* existing group: `p(D | v) p(G) (N - G) / G`
* new group: `p(D | v) p(G + 1) G`

which account for that state-dependent choice, so the move leaves the posterior exactly invariant (with
`prior_replicate = 1`, the default for this move). Two settings change the defaults:

* `uniform_sample_selection = TRUE` (default `FALSE`): draw `s` uniformly among all samples. Same posterior.
* `labelled_allocation_prior = FALSE` (default `TRUE`): evaluate `p(v | G) p(G)` once per partition, without its
  `G!` labellings, which penalises additional groups by a further `1/G!`.

## Noise variance in the globally coupled structure moves

In the globally coupled models the proposal of the global mean vector `mu*` is conditional on `sigma2`. The
parent-set and changepoint moves therefore first draw `sigma2` under the current structure and `mu` (coefficients
integrated out), hold it fixed for the proposal, the reverse proposal and the likelihood ratio
(`LogLikelihoodGivenSigma`), and keep it whether or not the move is accepted. After an allocation or threshold
move, which integrates `sigma2` out, it is redrawn before `mu` is sampled. Mixing a likelihood with `sigma2`
integrated out with a `mu` proposal conditional on the current `sigma2` does not leave the posterior invariant.
Uncoupled and homogeneous models have no such proposal and keep `sigma2` integrated out in their moves.
See `tests/test_coupled_exact_posterior.R`.

## Extra mu Gibbs step: `resample_mu_every_iteration` (globally coupled NH-DBN and GH-DBN)

In `LUME_NH(coupling = "global")`, `LUME_GH()` and `LUME_GH_static()`, the shared mean vector mu is proposed
jointly with a parent-set or changepoint move and only *written* if that move is accepted.
Once structure has converged and proposals are mostly rejected, mu's own resampling stops too, even though it
still has a well-defined Gaussian full conditional given the (now fixed) structure. `resample_mu_every_iteration
= TRUE` (default) adds an unconditional Gibbs redraw of mu, given the current structure, before sigma2/beta/delta2
are sampled each iteration - an extra valid Gibbs step, so it changes nothing about what the chain targets, only
how quickly mu (and beta, which is centred on it) mixes once structure has settled. `LUME_GH`'s group-allocation
step already redraws mu unconditionally once per block regardless of this setting (it is a collapsed Gibbs move,
not MH), so `FALSE` there means "once per block" rather than "never", unlike NH where `FALSE` reproduces the
basic schedule exactly. See `tests/test_mu_gibbs_step.R`.

## Scenario-conditional coefficient summaries

The structure that a coefficient belongs to - which changepoint segment (NH), which group (GH), which
threshold-defined interval (continuous static grouping) - varies from iteration to iteration, so pooling every
retained iteration's coefficients naively is not meaningful: `CoefficientSamples(fit, outcome)` handles this by
pooling only the iterations that share the modal segment/group *count*, which is a reasonable default but can
still mix together iterations that have, say, the same number of thresholds but at different locations.

`CoefficientSamplesByScenario(fit, outcome, min_probability = 0.05, top = NULL)` instead conditions on the
*exact* configuration: the changepoint set (NH), the shared threshold set (continuous static grouping), or the
shared partition up to relabelling (GH / discrete static grouping - group labels are canonically relabelled by
order of first appearance before comparing, since raw integer labels are exchangeable across iterations). It
returns a list of scenarios ordered by decreasing posterior probability, each with `$configuration` (a
human-readable description), `$probability`, `$n_iterations`, `$beta` (same shape as `CoefficientSamples()`), and
`$groups` (an H-length vector describing each segment/group - see below - or `NULL` for plain GH).
`PlotCoefficientPosteriorsByScenario(fit, outcome, ncols = 3, ..., scenario = 1)` is the plotting counterpart:
it draws ONE scenario per call - `scenario` selects which one by rank (1 = most probable) - laid out exactly like
`PlotCoefficientPosteriors()` (covariates wrapped into an `ncols`-wide grid). Call it once per scenario you want
to see (e.g. in a loop with `SavePlot()`/`dev.off()` around each call, one file per scenario, as in `example.R`'s
NH demo) rather than cramming every scenario into one figure - much more legible once there is more than a
couple. This is the right tool when the posterior visits a handful of genuinely distinct, recurring
configurations (e.g. two alternative threshold sets) and you want to see what the coefficients look like under
each one separately, rather than pooled. When the configuration is scattered across many near-unique values
instead (so `min_probability` keeps almost nothing), `CoefficientSamples()` / `PlotCoefficientPosteriors()`
remain the better tool. See `tests/test_scenario_summaries.R`.

Each panel is colour-coded and, except for plain GH, the scenario's groups are identified by a single legend
spanning the bottom of the figure (built from `$groups`), using a colour scheme that matches whether the
segments/groups have a natural order:

* NH segments and continuous static-grouping intervals are ordered (segment 1 is always earliest in time / lowest
  in the static variable, in every iteration), so `PlotCoefficientPosteriorsByScenario()` uses a sequential colour
  gradient (`grDevices::hcl.colors(H, "Viridis")`) and legends each one by the exact range it covers - the time
  range (`"t 12-30"`) for NH, the static-variable range (`"24.5 < z <= 29.3"`) for continuous grouping - computed
  from that scenario's own exact changepoint/threshold set.
* Discrete static-grouping profiles and plain GH sample groups have no natural order (canonical labels are just
  "order of first appearance", not a meaningful axis), so an ordinary qualitative palette (`rainbow()`) is used
  instead. Discrete grouping is legended by its member profiles (`"L1, L3"`); plain GH has no interpretable axis
  to describe a group by, so it is shown without a legend (unchanged from before).

## Learning a sparsely-observed outcome's own parameters only from its real time points: `restricted_times`

Some outcomes are genuinely observed only at a handful of time points and latent everywhere else - e.g. a
diagnosis made once, at the end of a follow-up period. The outcome's latent entries are still filled in normally by the Gibbs imputation step (so
self-loop / parent information still reaches them), but as far as that outcome's OWN parent-set, coefficient and
(for GH / GH_static) grouping updates are concerned, every one of those synthetic, self-generated transitions
counts exactly as much as the one genuinely-observed transition. With, say, 13 latent time points against one
real one, the real signal is outvoted roughly 12-to-1 by transitions the model generated from its own (still
converging) current estimate - this measurably shrinks the outcome's coefficients and flattens its structure
towards the prior, regardless of the true effect size or sample size (see `tests/test_restricted_times.R`'s
end-to-end scenario for a worked reproduction and fix).

`restricted_times = list(<variable> = <time value(s)>, ...)`, on all four public functions, fixes this: the
named variable's own parent-set / parameter updates (and, for GH / GH_static, its own term in the shared
grouping decision) are computed *only* from the transition(s) ending at the given time value(s) - not the full
series. Everything else (its latent entries, every other outcome's regression, the overall imputation) is
unaffected. Points to know:

* Every named time value must be a genuine data time point, must not be the very first one (there is no
  preceding transition to learn from there), and the variable must have **no missing values at exactly those
  time positions** for any sample - `restricted_times` picks out already-observed anchors, it does not create
  them. Violating any of this is an immediate error.
* **NH-DBN**: a restricted variable's changepoint search is skipped entirely (there is only ever one real
  transition, nothing to locate a changepoint from), so it keeps a single segment for the whole run.
* **GH-DBN / GH-DBN-static**: the restricted variable's own contribution to the shared group-allocation /
  threshold-set decision (`GroupCandidateScores`, `ThresholdLogPosterior`) is likewise computed only from its
  restricted time point(s), consistent with its own parameter updates.
* `prior_replicate`'s default for the threshold set (`LUME_GH_static`, `static_type = "continuous"`) is
  `(number of fitted variables) - length(restricted_times)`: a restricted variable contributes far less pooled
  evidence to the shared grouping decision than a fully-observed one, so counting it would over-temper the prior
  (still overridable explicitly; floored at 1).
* `alpha_delta`/`beta_delta`'s default (all four public functions) is automatically loosened for a restricted
  outcome - see the next section.

See `R/models/lume_engine.R` for the implementation (`RestrictedTimesSetup`, `UnitSufficientStatsRestricted` in
`R/stats/sufficient_statistics.R`) and `example.R`'s scenario 8 for a worked demonstration on GH-DBN-static.

## Per-outcome `alpha_delta`/`beta_delta`, and their default for a `restricted_times` outcome

`alpha_delta`/`beta_delta` (delta2's Inverse-Gamma prior: `beta ~ N(mu, sigma2*delta2*I)`) accept either a
single value (applied to every outcome, as before) or a numeric vector of length k (number of fitted variables),
one value per outcome **in data-column order** (the same order as `fit$variables`) - e.g. `alpha_delta =
c(2, 2, 5, 2)` gives the third fitted variable's regression its own, more informative prior. A length-k vector is
always used exactly as given, for every outcome, with no further adjustment.

When left at its (scalar) default, a `restricted_times` outcome's `beta_delta` is automatically scaled up by
`1 / frac`, where `frac` is the fraction of the time series it actually contributes to its own sufficient
statistics (`length(restricted_times[[v]]) / n_time`) - `alpha_delta` is left unchanged. The reasoning: reparametrise
`IG(alpha_delta, beta_delta)` as `Scaled-Inv-chi2(nu0, s0^2)` with `nu0 = 2*alpha_delta` (the prior's implied
pseudo-sample-size, i.e. how confident it is) and `s0^2 = beta_delta/alpha_delta` (its implied typical/target
delta2 value). Scaling `beta_delta` alone by `1/frac` raises `s0^2` by `1/frac` while leaving `nu0` (hence
`alpha_delta`) untouched - i.e. it keeps the SAME prior confidence as a fully-observed outcome, but raises the
prior's target scale in proportion to how much less real evidence this outcome actually has to fight it with.
This matters because delta2's posterior shape parameter is `alpha_delta + H*m/2` (H = groups, m = covariates)
and does **not** depend on the per-group sample size at all - for an outcome with many groups/covariates this
term dominates regardless of `alpha_delta`, so `alpha_delta` alone is a weak lever; `beta_delta`'s absolute
scale is what actually competes against the data's own evidence, which is why it (not `alpha_delta`) is the one
scaled here. Passing an explicit length-k vector for `beta_delta` (or `alpha_delta`) overrides this entirely,
for every outcome including restricted ones - useful once you've confirmed a particular scaling works and want
to pin it down, or want a different rule altogether. See `ResolveDeltaPrior()` / `ValidateDeltaPrior()` in
`R/models/lume_engine.R`, and `tests/test_restricted_times.R` for exact-math tests of the scaling rule.

## Imposing a fixed network structure / threshold set: `fixed_structure`, `fixed_thresholds` (`LUME_GH_static` only)

Running many independent chains on real data can surface genuine structural multimodality in the threshold set
(or, less commonly, the network structure): each chain confidently settles on its own configuration, but
different chains settle on different ones, because the shared decision pools marginal-likelihood evidence
across every fitted regression, some of which may carry little real signal for it. Rather than keep fighting
this at the sampling level, `LUME_GH_static` accepts a *given* structure and/or threshold set to impose instead
of searching for one - typically derived by model-averaging across several chains (e.g. thresholding the
averaged `EdgeInclusionProbabilities()` matrix, or taking the values with averaged `ThresholdProbabilities()`
above some cutoff) and then **retraining** with that consensus imposed, so the resulting parameter posterior is
conditional on one specific, externally-chosen structure/grouping - cleanly interpretable, rather than further
entangled with structural multimodality.

```r
fixed_structure = NULL    # NULL (default), or a k x k 0/1 matrix in the same convention as edge_scores (rows =
                          # children, columns = parents, diagonal = self-loop). All-or-nothing: specifies every
                          # outcome's parent set at once, no per-outcome opt-out.
fixed_thresholds = NULL   # NULL (default), or a numeric vector of threshold VALUES on the static variable's own
                          # scale (not candidate positions), e.g. c(27, 31). Continuous grouping only.
```

With either given, the corresponding Metropolis-Hastings search (`UpdateParentSet` / `UpdateThresholds`) is
skipped entirely for the whole run - the given structure/thresholds are used from the first iteration onward and
never change. Everything else keeps updating normally: regression parameters (mu, group-specific beta, sigma2,
psi2/delta2) and missing-data imputation are unaffected, so you still get a full posterior over those,
conditional on the fixed structure/grouping. `fixed_structure` must be consistent with `edge_scores`'
mandatory/forbidden edges when `structure_prior` uses expert scores (an inconsistent combination errors
clearly); `fixed_thresholds`' values must be genuine observed values of the static variable that satisfy
`min_group_size`, exactly like any threshold the sampler could have proposed itself.

Typical workflow, averaging several already-fitted chains:

```r
fits <- list(fit1, fit2, fit3)   # e.g. from RunChains(), or several LUME_GH_static() calls
mean_adj <- Reduce(`+`, lapply(fits, EdgeInclusionProbabilities)) / length(fits)
consensus_structure <- (mean_adj > 0.5) * 1L

tp <- lapply(fits, ThresholdProbabilities)
mean_prob <- rowMeans(sapply(tp, `[[`, "probability"))
consensus_thresholds <- tp[[1]]$value[mean_prob > 0.5]

fit_final <- LUME_GH_static(data, static, "gestational_age", "continuous",
                            fixed_structure = consensus_structure, fixed_thresholds = consensus_thresholds,
                            ...)   # remaining arguments as in the original fits
```

See `R/models/lume_engine.R` (`FixedStructureSetup`, `CheckFixedStructure`, `FixedThresholdsSetup`) for the
implementation and `tests/test_fixed_structure_thresholds.R` for exact-match and validation tests.

## Plausible clinical ranges: `variable_bounds`

```r
fit <- LUME_GH_static(data, static, "ga", "continuous", standardize = TRUE,
                      variable_bounds = list(FiO2 = c(0.21, 1), pH = c(6.5, 7.8), PaCO2 = c(NA, 150)))
```

Named list, one `c(lower, upper)` per continuous variable on its **original** (clinical) scale; `NA`/`+-Inf` leaves
that side open. Available in `LUME_DBN`, `LUME_NH`, `LUME_GH`, `LUME_GH_static` and `PredictLUME()`.

* **What is constrained.** The missing values of a bounded variable: its Gaussian full conditional (own regression +
  children + prior) is replaced by the same Gaussian *truncated* to the range, exactly as ordinal latents are
  truncated to their level's interval. The initial mean-based imputation is clipped into the range too. Imputed values
  - saved in `fit$missing$samples`, `fit$completed_data` and the `PredictLUME()` draws - therefore never leave it.
* **Standardization.** The bounds are mapped with the same mean/sd as the data (`(b - mean) / sd`), so they stay
  correct when `standardize = TRUE`; `fit$variable_bounds` keeps the original-scale matrix (columns `lower`,
  `upper`; `NULL` when none were given), and `PredictLUME()` uses it by default (override with its own
  `variable_bounds`).
* **Observed values are never altered.** Values outside the range are kept and counted in a warning (they are
  presumably errors worth cleaning in preprocessing); the parameters are learned from the Gaussian likelihood as
  usual - the range restricts what the model is allowed to *infer*, not the likelihood of the observed data.
* Ordinal variables cannot be bounded (their levels already constrain them); unknown names, malformed or empty ranges
  are errors. `RTruncNorm()` was made numerically safe for ranges many standard deviations away from the conditional
  mean (log-scale tail sampling), which matters for physical bounds such as FiO2 >= 0.21.

## Inference for new samples: `PredictLUME()`

```r
pr <- PredictLUME(fit, newdata, static = NULL, burn_in = 0.5, thin = 5, n_draws = NULL,
                  sweeps = 1, warmup_sweeps = 20, level = 0.95)
```

Takes the output of any `LUME_*` function, a long data.frame in the same format as the training data and, for a
`LUME_GH_static` fit, the static data.frame (`Sample_Id` + the grouping variable(s)). All parameters (parents,
`mu`, `beta`, `sigma2`, changepoints, thresholds) are **held fixed** at what each retained training iteration
learned; the `NA` cells of `newdata` (missing measurements) are
sampled from the same Gaussian full conditional used for imputation during training (own regression + children),
one systematic Gibbs sweep per retained iteration, conditionally on the observed entries. Observed entries are never changed, so the output is a
posterior predictive sample for every missing cell (it includes parameter uncertainty across iterations *and*
the process noise `sigma2`).

* **Missing / unknown static information.** A sample absent from `static`, with `NA` static values, or (discrete
  grouping) with a profile unseen in training, uses the **global mean vector `mu`** of every regression instead of
  a group's `beta` row - the population-level coefficients the groups are centred on. The same happens for every
  sample when `static = NULL`, and for `LUME_GH` fits (latent groups cannot be assigned from static data), so
  inference is possible in all those cases. `LUME_DBN`/`LUME_NH` have no groups. This is inference, not
  forecasting: `newdata` must have exactly the training time points (same number of time frames) for every model.
* **Original scale.** Continuous draws are mapped back with `fit$standardization` (`x * sd + mean`). Ordinal
  draws are latent values; the level is recovered with the cutpoints saved in `fit$ordinal$cutpoints`, rescaled
  by `fit$ordinal$standardization` (block used: `max(1, ceiling(iteration / imputation_period) - 1)`, the block
  whose resample produced the scale that iteration's parameters were estimated on). An *observed* ordinal entry
  constrains its latent value to its level's interval (truncated Gaussian, as in training).
* **Output** (class `lume_prediction`): `summary` (mean/sd/median/CI per inferred cell, plus modal `level` and
  `level_prob` for ordinal ones; ordinal mean/CI are on the latent scale), `draws` and `levels` (all draws),
  `level_probabilities` (long table), `completed_data` (input format; continuous cells at the posterior mean,
  ordinal cells at the modal level), `groups` (group row used per sample and draw, `NA` = global mean vector).
* **Cutpoint placement (`ordinal_cutpoint`).** Training only pins each level boundary between the largest latent of
  the lower level (`fit$ordinal$cutpoints`) and the smallest latent of the upper one (`fit$ordinal$cutpoints_upper`).
  By default (`"uniform"`) each draw places the boundary uniformly in that gap - its full conditional under a flat
  prior (Albert & Chib, 1993) - and uses the same draw both to truncate observed-level entries and to assign
  levels, so draws falling in the gap are shared between the two levels and the cutpoint uncertainty enters the
  level probabilities. `"lower"` puts the boundary at the gap's lower end, giving the whole gap to the upper level
  (a small bias towards higher levels, noticeable only for rare levels). Fits trained before `cutpoints_upper` was
  saved fall back to `"lower"` with a message: retrain to use the uniform placement.
* Ordinal levels never observed in training have no cutpoints, so a `newdata` value in such a level is an error.
* `warmup_sweeps` runs extra sweeps with the first retained iteration's parameters before recording (all unknown
  cells start at the standardised mean); raise it when many entries of a trajectory are missing.

## Simulating MAR missingness: `ApplyMARMissingness()`

```r
sim  <- SimulateData(model, N = 1, T = 100)
data <- ApplyMARMissingness(sim$data, rate = 0.3, truth = sim$truth, strength = 0.8)   # strength = 0: MCAR
attr(data, "missingness")$realised_rate
```

A Gaussian-copula (probit selection) mechanism: the cell of child `i` at time `t` is missing when
`strength * q + sqrt(1 - strength^2) * e > qnorm(1 - rate)`, with `e ~ N(0, 1)` and `q` the standardised linear
combination of the parents of `i` at `t - 1` (weights: the true coefficients, so cells with a high expected value
go missing, or `drivers = "random"`). Standardisation uses the exact moments of the generating linear-Gaussian
model (`DBNMoments()`). A missing parent is replaced by its last **observed** value, so the pattern depends on
observed data only (MAR); `driver_values = "true"` uses the hidden values instead (MNAR). Cells at `t = 0` and
variables without parents are MCAR.

### Missingness driven by always-observed roots: `RandomDBNStructure(n_roots = )`, `ApplyRootMARMissingness()`

```r
model <- NonHomogeneousDBN(k = 10, changepoints = EquallySpacedChangepoints(100, 4), epsilon = 0.3, n_roots = 3)
sim   <- SimulateData(model, N = 1, T = 100)
data  <- ApplyRootMARMissingness(sim$data, rate = 0.3, truth = sim$truth, strength = 0.8)
```

`n_roots` fixes the number of nodes without parents; every other node gets 1-5 parents (at least one, unlike the
default generator) and at least one of them is a root. `ApplyRootMARMissingness()` never removes roots; the other
variables go missing with the same copula mechanism as above, driven by the roots at `t - 1`. The drivers are always
observed, so the pattern is MAR whatever else is missing (no substitution of missing parents). Each variable is driven
by its own root parents (true edges), so the mechanism is informative about its value. `weights = "equal"`
(default) does not reuse the regression coefficients, so the mechanism parameters are distinct from the model
parameters. `rate` is the share of all entries (`rate_scope = "overall"`; 0.3 with 3 roots means 43% inside the 7
non-root variables) or of the incomplete variables (`"incomplete"`).

## Missing values with a flat prior (`missing_prior_var = Inf`)

By default every missing value has the Gaussian prior `N(missing_prior_mean, missing_prior_var)`. With
`missing_prior_var = Inf` the prior is flat for `t >= 1`. A missing value at `t = 0` has no regression of its own, so a
variable without children would have no full conditional; every missing value at `t = 0`, with or without children,
therefore takes a normal prior with the mean and variance of that variable's observed values (over all samples and time
points, on the model scale), which is available also with a single time series. Ordinal variables use `N(0, 1)`, the
scale of their latent representation.

## Baseline of the t = 0 cells: `baseline` (in `PredictLUME()`)

t = 0 has no regression, so by default (`baseline = "prior"`, as in training) a missing t = 0 cell only has its
prior (see above) plus its children at t = 1. `baseline = "gaussian"` replaces
the prior with a multivariate Gaussian fitted to the training t = 0 values (`fit$completed_data[, 1, ]`, model scale),
whose mean is linear in the static variables for a `LUME_GH_static` fit when `static` is given (e.g. the baseline
weight depends on gestational age); samples without static values use the pooled mean. Each missing t = 0 cell is
drawn from its conditional given the other t = 0 values of the sample (`BaselineGaussian()`/`BaselineConditional()`).
Use it whenever t = 0 is largely unknown: new patients described only by static data, interventions from t = 0.

## Interventional queries: `interventions` and `InterventionalContrast()`

```r
# do(): fix cells from outside the system, infer the rest
pr <- PredictLUME(fit, newdata, static,
                  interventions = list(ventilation_support = list(value = "invasive", times = 3:13)),
                  baseline = "gaussian")

# compare regimes, per posterior draw
ic <- InterventionalContrast(fit, newdata, static = static,
        regimes = list(non_invasive = list(ventilation_support = list(value = "non invasive", times = 0:13)),
                       invasive     = list(ventilation_support = list(value = "invasive",     times = 0:13))),
        target  = list(variable = "BPD", times = 13, levels = c("moderate", "severe")),
        replicates = 100, n_draws = 200)
ic$contrasts   # P(target | do(invasive)) - P(target | do(non invasive)): mean, CI, prob_positive
```

* **Specification.** `interventions` is a named list (name = variable) of `list(value, times, samples)` (or just
  the value: every time point and sample). `value` is on the original scale (continuous, inside its plausible
  range) or a level label (ordinal), with length 1 or one per time point. A variable can appear more than once,
  so dynamic regimes ("non-invasive until day 2, invasive afterwards") are two entries with the same name.
* **Graph surgery.** Intervened cells are fixed and are cut from the full conditional of their parents
  (`MissingFullConditional(cut = )`): a missing FiO2 at t - 1 is no longer pulled towards values that "explain"
  the intervened ventilation at t. Their children use them as usual, which carries the effect forward (lag-1
  edges: do(X^t) acts from t + 1). An intervened ordinal level acts through a latent value drawn, per retained
  iteration, from N(0, 1) truncated to the level's interval (`intervention_latent = "random"`; `"mean"` uses
  its mean). Intervened t = 0 cells are marginalised out of the Gaussian baseline.
* **History.** `after_intervention = "drop"` (default) sets to `NA`, and infers, every observed value after a sample's
  first intervened time point: those values happened under the factual treatment, and conditioning on them
  would answer a counterfactual question, not an interventional one. The history up to that point is kept, so
  "intervene from day t0 on a real patient" conditions on what was seen before t0. `"keep"` conditions on everything.
* **`InterventionalContrast()`** runs `PredictLUME()` once per regime with the same retained iterations and random
  seed (common random numbers), copies every patient `replicates` times (same parameter draw, independent
  imputations) and averages the target over the copies, per draw: P(level in `levels`) for an ordinal target,
  P(value > `threshold`) or the expected value (original scale) for a continuous one. `contrasts` summarises,
  per sample and for the average over samples, the per-draw difference against the `reference` regime. The interval
  reflects parameter and structural uncertainty (each draw has its own parent sets), plus Monte Carlo error of
  order 1/sqrt(replicates). Defaults: `sweeps = 3`, `baseline = "gaussian"`.
* **Assumptions.** The answer is as causal as the network. Confounding by indication matters most in a NICU: sicker
  infants get the treatment and the outcome, and severity not captured by the measured parents biases the effect.
  Effects are lag-1 only, and the edges are learned with an expert prior, which helps but does not make them
  causal by construction.

## Recovering the original scale: `fit$standardization` and `fit$ordinal$standardization`/`cutpoints`

`standardize = TRUE` fits every continuous variable on a standardized (mean 0, variance 1) scale, and an
ordinal variable's latent representation is additionally re-standardized every imputation block (its scale is
otherwise unidentified). Both are now reported in the fit, so anything stored on the
standardized scale (coefficients, `completed_data`, a simulated forecast) can be mapped back to the original,
clinical units:

```r
fit$standardization          # list(mean = <length-k named vector>, sd = <length-k named vector>), one entry
                             # per variable - the ONE-TIME mean/sd used to standardize that variable at the
                             # start of training. NA for ordinal variables (see below) and throughout when
                             # standardize = FALSE.

fit$ordinal$standardization  # list(mean = <n_blocks x n_ordinal matrix>, sd = <same>) - an ordinal variable's
                             # OWN mean/sd, recomputed every imputation block (its latent scale keeps shifting
                             # as new values are sampled, unlike the one-time standardization above).
fit$ordinal$cutpoints        # named list, one entry per ordinal variable, each an
                             # n_blocks x (number of observed levels - 1) matrix: the latent-scale boundary
                             # separating each pair of consecutive levels, recorded at the end of every
                             # imputation block, on that block's PRE-standardization scale.
```

To un-standardize a continuous variable: `raw = standardized * fit$standardization$sd[v] + fit$standardization$mean[v]`.
To put a saved ordinal cutpoint on the same (post-standardization) scale as `completed_data`, for a given block
`b` and variable `v`: `(fit$ordinal$cutpoints[[v]][b, ] - fit$ordinal$standardization$mean[b, v]) / fit$ordinal$standardization$sd[b, v]`
- this is exactly what maps a sampled latent value at block `b` back to the level it falls in.

See `StandardizeDataArray()` (`R/data/data_preparation.R`) and `ResampleOrdinalLatents()`/
`StandardizeOrdinalColumns()` (`R/missing/ordinal_latent_update.R`) for the implementation, and
`tests/test_standardization_output.R` for exact-match and end-to-end consistency tests.

## Tests

```
Rscript LUME/tests/run_tests.R                 # everything
Rscript LUME/tests/run_tests.R test_proposals.R  # one file
```

* `test_proposals.R`: exact Hastings ratios and exact stationary distributions of the parent-set and changepoint kernels.
* `test_group_allocation.R`: normalisation of the allocation prior; candidate scores equal a full recomputation; `LUME_GH`'s `prior_replicate` validation and its exact scaling of `LogGroupAllocationPrior`.
* `test_allocation_options.R`: the allocation move reproduces the exact posterior with both ways of picking the sample, with and without `labelled_allocation_prior`.
* `test_missing_fcd.R`: missing-value full conditional equals numerical derivatives of the joint density (all boundary cases).
* `test_exact_posterior.R`: `LUME_DBN` reproduces the exact (enumerated) posterior edge probabilities on complete data.
* `test_coupled_exact_posterior.R`: the parent-set and changepoint moves of the globally coupled models reproduce the exact posterior.
* `test_expert_prior.R`: expert prior normalisation, Hastings ratio with mandatory edges, initial network, and the exact posterior with edge scores.
* `test_static_grouping.R`: unit statistics with a sample-to-unit map, threshold prior, exact proposals with restricted candidate positions, threshold kernel targets the posterior, recovery for discrete and continuous static variables, `exponential+poisson`'s steepening count penalty and its effect on over-fragmentation, `prior_replicate`'s scope (scales the count-based penalty only, a no-op under plain `"exponential"`) and its effect on over-fragmentation.
* `test_mu_gibbs_step.R`: `resample_mu_every_iteration` behaves as documented for NH and GH (mu frozen vs. refreshed across structure-stable iterations), and recovery is unaffected by the setting.
* `test_scenario_summaries.R`: `CoefficientSamplesByScenario()` on hand-built iterations with known changepoint sets, threshold sets and (label-switched) partitions - exact scenario probabilities, exact beta-row stacking (including the relabelling permutation for GH-style group labels), and exact `$groups` labels (time ranges, value ranges, member profiles); smoke tests of both it and `PlotCoefficientPosteriorsByScenario()` on real NH, plain GH, and GH_static (discrete and continuous) fits.
* `test_ordinal.R`: level parsing and validation, order-respecting initial latent values, the truncated-normal sampler against its known mean/variance, the global ordering invariant across many resampling calls (and after standardisation), and recovery of a discretised variable's true underlying continuous values.
* `test_end_to_end.R`: structure / changepoint / group recovery on simulated data with missing values.
* `test_outputs_and_plots.R`: summaries, diagnostics and every plot run.
