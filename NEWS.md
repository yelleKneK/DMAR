# DMAR 1.2.0

DMAR now requires R 4.5.0 or later.

## New Functions

* Two groups with a binary outcome: `risk_difference()`, `risk_ratio()`,
  `odds_ratio()`, `nnt_from_risk_difference()` and
  `equivalence_proportion()`, planned with `ss_power_prop()`,
  `ss_aipe_prop_diff()` and `ss_power_equivalence_prop()`.
* Contingency tables: `phi()`, `cramers_V()`, `goodman_kruskal_gamma()`
  and `somers_d()`, with `ss_power_cramers_V()`.
* Reliability and items: `reliability_lambda6()`,
  `reliability_split_half()`, `reliability_alpha_stratified()`,
  `generalizability_study()`, `kendall_w()`, `item_correlations()`,
  `item_diagnostics()`, `score_scales()` and `substantive_validity()`.
* Factor analysis: `factor_suitability()`, `reduced_eigenvalues()`,
  `compare_factor_structures()`, `fa_compare_loadings()`,
  `fa_compare_correlations()`, `invariance_cfi()`,
  `equivalence_bifactor_domain()` and `ss_factor_count_recovery()`.
* Fit of structural equation models: `sem_fit_bootstrap_ci()`,
  `sem_fit_difference_ci()`, `sem_fit_growth_ci()`, `sem_fit_missing()`,
  `sem_fit_multilevel()`, `sem_fit_ordinal()`, `sem_fit_small_sample()`,
  `sem_fit_structural()`, `equivalence_sem_fit_tsize()`,
  `sem_local_fit()`, `sem_h1_eligibility()`, `sem_selection_stability()`,
  `plot_sem_fit_design()`, `ss_aipe_srmr()` and
  `ss_aipe_srmr_sensitivity()`.
* Structural relations: `ci_sem_R2()`, a profile likelihood interval for
  the R squared of a latent outcome, planned with `ss_aipe_sem_R2()`,
  `ss_power_sem_R2()` and `ss_sem_R2_sensitivity()`; also
  `sem_between_construct_test()`, `sem_loading_drift()`,
  `sem_sam_correlations()`, `sem_sam_standardized()` and
  `sem_fiml_information()`.
* Regression and multivariate association: `canonical_correlation()`,
  `set_correlation()`, `relative_importance()`, `delta_method()`,
  `var_r_empirical()` and `cles_r()`.
* Group comparisons: `levene_test()`, `yuen_t()`, `ci_trimmed_mean()`,
  `contrast_family()`, `ci_ete()`, `dmar_emmeans()` and
  `equivalence_margins()`.
* Areas under ROC curves: `auc_pooled()`, `auc_by_cluster()` and
  `auc_difference()`.
* Power: `ss_power_alpha()`, `ss_power_icc()`, `ss_power_cv()`,
  `ss_power_omega_squared()`, `ss_power_cliff_delta()` and
  `ss_power_pairwise_family()`.
* Also `average_rate_of_change()`, `descriptives_grouped()`,
  `meta_ratio()`, `cv_asymptotic_variance()`,
  `unbiased_central_moments()`, `density_nc_t()` and `plot_bayes_t()`.

Many existing functions gain options; their help pages describe them.
Every figure in the vignettes has a caption and a description for screen
readers.

## Renamed Arguments and Output

A call that uses a 1.1.0 name stops with an error.

| DMAR 1.1.0 | DMAR 1.2.0 | Functions |
| --- | --- | --- |
| `n_resamples` | `R` | `randomization_test()`, `randomization_test_paired()`, `vargha_delaney_A()`, `procrustes_phi()` (also its count row) |
| `print_iter` | `progress` | the 31 sensitivity and power functions that took it |
| `conf_level` | `credible_level` | `bayes_one_sample_t()`, `bayes_paired_t()`, `bayes_independent_t()` |
| `SSwithin_x` | `SS_within_X` | `ci_c_ancova()`, `ci_sc_ancova()` |
| `B` | `G` | `factor_count()`, `parallel_analysis()` |
| `B` | `D` | `mediation_mbco()`, `plot_mediation_mbco()`, `ss_aipe_indirect_effect()`, `ss_aipe_indirect_effect_sensitivity()` |
| `method` | `ci_method` | `ci_eta_squared_generalized()` |
| `boot = TRUE` | `ci_method = "percentile"` | `krippendorff_alpha()` |
| `verify_ss` | `method` | `ss_aipe_R2()` |
| `assurance_method` | `method` | `ss_aipe_rc()`, `ss_aipe_reg_coef()`, `ss_aipe_sc()`, `ss_aipe_sc_ancova()`, `ss_aipe_smd()`, `ss_aipe_src()` and their sensitivity functions |
| `alpha_level = a` | `conf_level = 1 - 2*a` | `ss_aipe_equivalence_r()`, `ss_aipe_equivalence_smd()` |
| `detail` | `verbose` | `ss_aipe_sem_path()` |
| `verbose` | `progress` | `ss_aipe_reliability()` |

* In the indirect-effect planners, `method = "closed_form"` becomes
  `method = "analytic", ci_method = "wald"`, and `method = "monte_carlo"`
  becomes `method = "simulation", ci_method = "monte_carlo"`.
* `htmt()` forms a bootstrap interval only with `ci_method = "percentile"`.
* `ss_aipe_cliff_delta()` with `assurance` requires `assurance_event`,
  `"conditional"` or `"joint"`.
* The Bayesian *t* summaries name the standardized effect
  `standardized_posterior_median`, `standardized_posterior_mean`,
  `standardized_credible_lower` and `standardized_credible_upper` (1.1.0:
  `delta_posterior_median`, `delta_posterior_mean`, `delta_lower`,
  `delta_upper`), the raw effect `unstandardized_posterior_median`,
  `unstandardized_credible_lower` and `unstandardized_credible_upper`
  (1.1.0: `raw_posterior_median`, `raw_lower`, `raw_upper`), and
  `p_delta_positive` is `posterior_probability_effect_positive`.
* `glance()` of an `mlmr_mv()` fit reports `n_responses` (1.1.0:
  `n.responses`).
* Results of `mlmr()`, `mlmr_mv()`, `correlations_test()` and
  `orthogonal_polynomial()` have a first class named for the package,
  such as `dmar_mlmr`; the 1.1.0 classes follow, so `inherits()` works.
* Fitted tables carry a result record. `rbind()` of two results gives a
  plain data frame, and `dplyr::bind_rows()` of DMAR results is refused;
  stack `as.data.frame()` copies instead. Print a table saved by 1.1.0
  with `as.data.frame()`.
* Whole-number defaults are integers (for example `B = 10000L`).
* The warning class `dmar_nc_F_clamp_search` is gone. `ss_aipe_R2()` and
  `ss_aipe_omega_squared()` warn with `dmar_nc_F_clamp` only when the
  interval at the returned sample size has a lower limit of 0.

## Changed Defaults

* Eta squared and omega squared from a fitted model use Type III sums of
  squares for a full-rank model with an intercept (1.1.0: sequential
  Type I); `ss_type` chooses. Unbalanced factorial designs and ANCOVA
  can give different values.
* `ss_aipe_R2()` chooses a full-width plan by Monte Carlo simulation;
  `method = "analytic"` gives the analytical plan and `seed` reproduces a
  simulated one.
* Planners for standardized ANCOVA contrasts use analytic mean width and
  simulated assurance, and planners for regression slopes with random
  normal predictors use the exact mean width or assurance of the central
  interval. Plans can change.
* `ss_aipe_equivalence_r_sensitivity()` and
  `ss_aipe_equivalence_smd_sensitivity()` simulate the 90% interval;
  `conf_level = 0.95` gives the 1.1.0 results.
* `mr_cv()` given data returns all seven stopping-rule quantities;
  `verbose = FALSE` gives the three rows of 1.1.0.

## Changed Results

* Ordered-category `fa_confirmatory()` models, including `cfa_k()` and
  `cfa_2()`, estimate every threshold. Degrees of freedom, robust fit
  indices and standard errors differ from 1.1.0, which held the
  thresholds at their sample values.
* `measurement_invariance()` for ordered items reports the scaled fit
  indices at every rung when a rung constrains the thresholds, where the
  robust indices are not defined. 1.1.0 could report a robust CFI of 1
  for a rung that did not fit. `sem_fit_measures()` gives `NA` for the
  robust indices of such a fit.
* `reliability_alpha(estimator = "model_implied")` with `ci_method =
  "mlr"` or `"mlr_logistic"` uses an observed-information standard error.
  The 1.1.0 interval could be too narrow when loadings differed.
* `ci_R2()` with random predictors finds lower limits below 1e-6 that
  1.1.0 placed near 1. `ss_aipe_R2()` changes where its search passed such
  a sample size, and an analytical assurance plan with random predictors
  also checks the upper planning interval (R squared .12, three
  predictors, width .50, assurance .80: 37 rather than 29).
* With random predictors, `ci_R2()`, `ci_R()` and `plot_R2()` compute
  their limits from the exact distribution of the sample R squared, and
  `ss_power_R2()`, `ss_power_R2_change()`, `ss_aipe_R2()` and the
  sensitivity functions that plan with them use it as well, where 1.1.0
  used a three-moment approximation. Limits move by up to .06 with 10
  cases and by less than .001 with 50 or more (R squared .02, one
  predictor, 10 cases, 99%: an upper limit of .6125 rather than .5552),
  power by up to .0043, and a planned sample size rarely by more than a
  case (R squared .70, one predictor, power .95: 12 rather than 11). An
  analytical assurance plan can move more (R squared .03, one predictor,
  width .20, assurance .99: 204 rather than 148).
* `ci_nc_F()` and `ci_nc_chisq()` invert very small tail probabilities
  directly, so a limit that 1.1.0 set to 0 can be positive.
* F quantiles are exact beyond 400,000 degrees of freedom, where R's
  `qf()` approximates. The Feldt intervals of `reliability_alpha()`,
  `reliability_kr20()` and `reliability_omega()`, and the `icc()`
  intervals, were too narrow in 1.1.0 once an error df passed 400,000:
  with five items (N of 100,002 or more) a 95% Feldt interval covered
  .920, and alpha .80 with N = 150,001 had [.79857, .80143] rather than
  [.79840, .80160]. `variance_components_mls()`, `cv_f()`,
  `cv_bonferroni_f()` and `convert_chisq_F()` change there as well.
* `icc()`, `anova_within()`, `mauchly_test()` and `epsilon_corrections()`
  report scores with no error variation at their limits, with a
  `dmar_error_variance_zero` warning, where 1.1.0 reported values made of
  rounding error.
* The Bayesian *t* functions compute the posterior on a grid over its
  mass. Summaries move near the fourth decimal at moderate N and more at
  large N, and Bayes factors for narrow posteriors are corrected.
* `ss_aipe_cliff_delta()` gives each group at least two observations.
* The R squared sensitivity functions with fixed predictors generate the
  requested population effect, and `ss_aipe_R2_sensitivity()` summarizes
  the replications that returned both limits. Seeded fixed-design
  results change.
* Parallel cluster-randomized simulations and bootstrap imputations use
  one L'Ecuyer-CMRG stream per replication. Seeded results differ from
  1.1.0 and now agree across serial, forked and socket runs.
* `diagnosis_agreement` matches Table 1 of Cohen (1968); 1.1.0
  interchanged the judges, which changes rater margins and directional
  comparisons.
* Calls that stopped with an unclassed error in 1.1.0 now return a result
  (`ss_aipe_c()`, `ss_aipe_c_ancova()` and `ss_aipe_smd()` for wide
  targets; `reliability_omega_categorical(missing = "mi")` without an
  interval) or a classed refusal (`ci_R2()` for inputs with no interval,
  `cfa_1()` with ordered items, `mlmr()` and `mlmr_mv()` when standard
  errors cannot be computed). `sem_information_criteria()` and
  `compare_sem()` refuse IBIC and SPBIC for a parameter held at a bound,
  and `fraction_missing_information()` refuses a fit on an active
  inequality bound.
* A sample size, standard error or within-group sum of squares of zero or
  below, and a negative standard deviation or error variance, are refused
  by name in `ci_c()`, `ci_sc()`, `ci_c_ancova()`, `ci_c_ancova_bp()`,
  `ci_sc_ancova()`, `ci_reg_coef()`, `ci_src()`, `ci_smd()`,
  `ci_smd_c()`, `smd()`, `smd_c()`, `expected_R2()`, `var_R2()`,
  `signal_to_noise_R2()`, `ss_aipe_pcm()`, `ss_power_pcm()` and
  `ss_power_reg_coef()`. 1.1.0 computed with some of them, and could
  return reversed or infinite limits.
* The table of `correlations_test(format = "latex")` escapes the percent
  sign in its caption, which kept the 1.1.0 table from compiling.
