# Changelog

## DMAR 1.2.0

CRAN release: 2026-12-21

DMAR now requires R 4.5.0 or later.

### New Functions

- Two groups with a binary outcome:
  [`risk_difference()`](https://yelleknek.github.io/DMAR/reference/risk_difference.md),
  [`risk_ratio()`](https://yelleknek.github.io/DMAR/reference/risk_difference.md),
  [`odds_ratio()`](https://yelleknek.github.io/DMAR/reference/risk_difference.md),
  [`nnt_from_risk_difference()`](https://yelleknek.github.io/DMAR/reference/nnt_from_risk_difference.md)
  and
  [`equivalence_proportion()`](https://yelleknek.github.io/DMAR/reference/equivalence_proportion.md),
  planned with
  [`ss_power_prop()`](https://yelleknek.github.io/DMAR/reference/ss_power_prop.md),
  [`ss_aipe_prop_diff()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_prop_diff.md)
  and
  [`ss_power_equivalence_prop()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_prop_diff.md).
- Contingency tables:
  [`phi()`](https://yelleknek.github.io/DMAR/reference/phi.md),
  [`cramers_V()`](https://yelleknek.github.io/DMAR/reference/phi.md),
  [`goodman_kruskal_gamma()`](https://yelleknek.github.io/DMAR/reference/goodman_kruskal_gamma.md)
  and
  [`somers_d()`](https://yelleknek.github.io/DMAR/reference/goodman_kruskal_gamma.md),
  with
  [`ss_power_cramers_V()`](https://yelleknek.github.io/DMAR/reference/ss_power_cramers_V.md).
- Reliability and items:
  [`reliability_lambda6()`](https://yelleknek.github.io/DMAR/reference/reliability_lambda6.md),
  [`reliability_split_half()`](https://yelleknek.github.io/DMAR/reference/reliability_split_half.md),
  [`reliability_alpha_stratified()`](https://yelleknek.github.io/DMAR/reference/reliability_alpha_stratified.md),
  [`generalizability_study()`](https://yelleknek.github.io/DMAR/reference/generalizability_study.md),
  [`kendall_w()`](https://yelleknek.github.io/DMAR/reference/kendall_w.md),
  [`item_correlations()`](https://yelleknek.github.io/DMAR/reference/item_correlations.md),
  [`item_diagnostics()`](https://yelleknek.github.io/DMAR/reference/item_diagnostics.md),
  [`score_scales()`](https://yelleknek.github.io/DMAR/reference/score_scales.md)
  and
  [`substantive_validity()`](https://yelleknek.github.io/DMAR/reference/substantive_validity.md).
- Factor analysis:
  [`factor_suitability()`](https://yelleknek.github.io/DMAR/reference/factor_suitability.md),
  [`reduced_eigenvalues()`](https://yelleknek.github.io/DMAR/reference/reduced_eigenvalues.md),
  [`compare_factor_structures()`](https://yelleknek.github.io/DMAR/reference/compare_factor_structures.md),
  [`fa_compare_loadings()`](https://yelleknek.github.io/DMAR/reference/fa_compare_loadings.md),
  [`fa_compare_correlations()`](https://yelleknek.github.io/DMAR/reference/fa_compare_correlations.md),
  [`invariance_cfi()`](https://yelleknek.github.io/DMAR/reference/invariance_cfi.md),
  [`equivalence_bifactor_domain()`](https://yelleknek.github.io/DMAR/reference/equivalence_bifactor_domain.md)
  and
  [`ss_factor_count_recovery()`](https://yelleknek.github.io/DMAR/reference/ss_factor_count_recovery.md).
- Fit of structural equation models:
  [`sem_fit_bootstrap_ci()`](https://yelleknek.github.io/DMAR/reference/sem_fit_bootstrap_ci.md),
  [`sem_fit_difference_ci()`](https://yelleknek.github.io/DMAR/reference/sem_fit_difference_ci.md),
  [`sem_fit_growth_ci()`](https://yelleknek.github.io/DMAR/reference/sem_fit_growth_ci.md),
  [`sem_fit_missing()`](https://yelleknek.github.io/DMAR/reference/sem_fit_missing.md),
  [`sem_fit_multilevel()`](https://yelleknek.github.io/DMAR/reference/sem_fit_multilevel.md),
  [`sem_fit_ordinal()`](https://yelleknek.github.io/DMAR/reference/sem_fit_ordinal.md),
  [`sem_fit_small_sample()`](https://yelleknek.github.io/DMAR/reference/sem_fit_small_sample.md),
  [`sem_fit_structural()`](https://yelleknek.github.io/DMAR/reference/sem_fit_structural.md),
  [`equivalence_sem_fit_tsize()`](https://yelleknek.github.io/DMAR/reference/equivalence_sem_fit_tsize.md),
  [`sem_local_fit()`](https://yelleknek.github.io/DMAR/reference/sem_local_fit.md),
  [`sem_h1_eligibility()`](https://yelleknek.github.io/DMAR/reference/sem_h1_eligibility.md),
  [`sem_selection_stability()`](https://yelleknek.github.io/DMAR/reference/sem_selection_stability.md),
  [`plot_sem_fit_design()`](https://yelleknek.github.io/DMAR/reference/plot_sem_fit_design.md),
  [`ss_aipe_srmr()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_srmr.md)
  and
  [`ss_aipe_srmr_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_srmr_sensitivity.md).
- Structural relations:
  [`ci_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ci_sem_R2.md),
  a profile likelihood interval for the R squared of a latent outcome,
  planned with
  [`ss_aipe_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ss_sem_R2.md),
  [`ss_power_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ss_sem_R2.md)
  and
  [`ss_sem_R2_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_sem_R2_sensitivity.md);
  also
  [`sem_between_construct_test()`](https://yelleknek.github.io/DMAR/reference/sem_between_construct_test.md),
  [`sem_loading_drift()`](https://yelleknek.github.io/DMAR/reference/sem_loading_drift.md),
  [`sem_sam_correlations()`](https://yelleknek.github.io/DMAR/reference/sem_sam_correlations.md),
  [`sem_sam_standardized()`](https://yelleknek.github.io/DMAR/reference/sem_sam_standardized.md)
  and
  [`sem_fiml_information()`](https://yelleknek.github.io/DMAR/reference/sem_fiml_information.md).
- Regression and multivariate association:
  [`canonical_correlation()`](https://yelleknek.github.io/DMAR/reference/canonical_correlation.md),
  [`set_correlation()`](https://yelleknek.github.io/DMAR/reference/canonical_correlation.md),
  [`relative_importance()`](https://yelleknek.github.io/DMAR/reference/relative_importance.md),
  [`delta_method()`](https://yelleknek.github.io/DMAR/reference/delta_method.md),
  [`var_r_empirical()`](https://yelleknek.github.io/DMAR/reference/var_r_empirical.md)
  and
  [`cles_r()`](https://yelleknek.github.io/DMAR/reference/cles_r.md).
- Group comparisons:
  [`levene_test()`](https://yelleknek.github.io/DMAR/reference/levene_test.md),
  [`yuen_t()`](https://yelleknek.github.io/DMAR/reference/yuen_t.md),
  [`ci_trimmed_mean()`](https://yelleknek.github.io/DMAR/reference/yuen_t.md),
  [`contrast_family()`](https://yelleknek.github.io/DMAR/reference/contrast_family.md),
  [`ci_ete()`](https://yelleknek.github.io/DMAR/reference/ci_ete.md),
  [`dmar_emmeans()`](https://yelleknek.github.io/DMAR/reference/dmar_emmeans.md)
  and
  [`equivalence_margins()`](https://yelleknek.github.io/DMAR/reference/equivalence_margins.md).
- Areas under ROC curves:
  [`auc_pooled()`](https://yelleknek.github.io/DMAR/reference/auc_pooled.md),
  [`auc_by_cluster()`](https://yelleknek.github.io/DMAR/reference/auc_by_cluster.md)
  and
  [`auc_difference()`](https://yelleknek.github.io/DMAR/reference/auc_difference.md).
- Power:
  [`ss_power_alpha()`](https://yelleknek.github.io/DMAR/reference/ss_power_measurement.md),
  [`ss_power_icc()`](https://yelleknek.github.io/DMAR/reference/ss_power_measurement.md),
  [`ss_power_cv()`](https://yelleknek.github.io/DMAR/reference/ss_power_measurement.md),
  [`ss_power_omega_squared()`](https://yelleknek.github.io/DMAR/reference/ss_power_measurement.md),
  [`ss_power_cliff_delta()`](https://yelleknek.github.io/DMAR/reference/ss_power_cliff_delta.md)
  and
  [`ss_power_pairwise_family()`](https://yelleknek.github.io/DMAR/reference/ss_power_pairwise_family.md).
- Also
  [`average_rate_of_change()`](https://yelleknek.github.io/DMAR/reference/average_rate_of_change.md),
  [`descriptives_grouped()`](https://yelleknek.github.io/DMAR/reference/descriptives_grouped.md),
  [`meta_ratio()`](https://yelleknek.github.io/DMAR/reference/meta_ratio.md),
  [`cv_asymptotic_variance()`](https://yelleknek.github.io/DMAR/reference/cv_asymptotic_variance.md),
  [`unbiased_central_moments()`](https://yelleknek.github.io/DMAR/reference/unbiased_central_moments.md),
  [`density_nc_t()`](https://yelleknek.github.io/DMAR/reference/density_nc_t.md)
  and
  [`plot_bayes_t()`](https://yelleknek.github.io/DMAR/reference/plot_bayes_t.md).

Many existing functions gain options; their help pages describe them.
Every figure in the vignettes has a caption and a description for screen
readers.

### Renamed Arguments and Output

A call that uses a 1.1.0 name stops with an error.

| DMAR 1.1.0 | DMAR 1.2.0 | Functions |
|----|----|----|
| `n_resamples` | `R` | [`randomization_test()`](https://yelleknek.github.io/DMAR/reference/randomization_test.md), [`randomization_test_paired()`](https://yelleknek.github.io/DMAR/reference/randomization_test_paired.md), [`vargha_delaney_A()`](https://yelleknek.github.io/DMAR/reference/vargha_delaney_A.md), [`procrustes_phi()`](https://yelleknek.github.io/DMAR/reference/procrustes_phi.md) (also its count row) |
| `print_iter` | `progress` | the 31 sensitivity and power functions that took it |
| `conf_level` | `credible_level` | [`bayes_one_sample_t()`](https://yelleknek.github.io/DMAR/reference/bayes_one_sample_t.md), [`bayes_paired_t()`](https://yelleknek.github.io/DMAR/reference/bayes_paired_t.md), [`bayes_independent_t()`](https://yelleknek.github.io/DMAR/reference/bayes_independent_t.md) |
| `SSwithin_x` | `SS_within_X` | [`ci_c_ancova()`](https://yelleknek.github.io/DMAR/reference/ci_c_ancova.md), [`ci_sc_ancova()`](https://yelleknek.github.io/DMAR/reference/ci_sc_ancova.md) |
| `B` | `G` | [`factor_count()`](https://yelleknek.github.io/DMAR/reference/factor_count.md), [`parallel_analysis()`](https://yelleknek.github.io/DMAR/reference/parallel_analysis.md) |
| `B` | `D` | [`mediation_mbco()`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md), [`plot_mediation_mbco()`](https://yelleknek.github.io/DMAR/reference/plot_mediation_mbco.md), [`ss_aipe_indirect_effect()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_indirect_effect.md), [`ss_aipe_indirect_effect_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_indirect_effect_sensitivity.md) |
| `method` | `ci_method` | [`ci_eta_squared_generalized()`](https://yelleknek.github.io/DMAR/reference/ci_eta_squared_generalized.md) |
| `boot = TRUE` | `ci_method = "percentile"` | [`krippendorff_alpha()`](https://yelleknek.github.io/DMAR/reference/krippendorff_alpha.md) |
| `verify_ss` | `method` | [`ss_aipe_R2()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2.md) |
| `assurance_method` | `method` | [`ss_aipe_rc()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_rc.md), [`ss_aipe_reg_coef()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reg_coef.md), [`ss_aipe_sc()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_sc.md), [`ss_aipe_sc_ancova()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_sc_ancova.md), [`ss_aipe_smd()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_smd.md), [`ss_aipe_src()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_src.md) and their sensitivity functions |
| `alpha_level = a` | `conf_level = 1 - 2*a` | [`ss_aipe_equivalence_r()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_r.md), [`ss_aipe_equivalence_smd()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_smd.md) |
| `detail` | `verbose` | [`ss_aipe_sem_path()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_sem_path.md) |
| `verbose` | `progress` | [`ss_aipe_reliability()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reliability.md) |

- In the indirect-effect planners, `method = "closed_form"` becomes
  `method = "analytic", ci_method = "wald"`, and
  `method = "monte_carlo"` becomes
  `method = "simulation", ci_method = "monte_carlo"`.
- [`htmt()`](https://yelleknek.github.io/DMAR/reference/htmt.md) forms a
  bootstrap interval only with `ci_method = "percentile"`.
- [`ss_aipe_cliff_delta()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cliff_delta.md)
  with `assurance` requires `assurance_event`, `"conditional"` or
  `"joint"`.
- The Bayesian *t* summaries name the standardized effect
  `standardized_posterior_median`, `standardized_posterior_mean`,
  `standardized_credible_lower` and `standardized_credible_upper`
  (1.1.0: `delta_posterior_median`, `delta_posterior_mean`,
  `delta_lower`, `delta_upper`), the raw effect
  `unstandardized_posterior_median`, `unstandardized_credible_lower` and
  `unstandardized_credible_upper` (1.1.0: `raw_posterior_median`,
  `raw_lower`, `raw_upper`), and `p_delta_positive` is
  `posterior_probability_effect_positive`.
- `glance()` of an
  [`mlmr_mv()`](https://yelleknek.github.io/DMAR/reference/mlmr_mv.md)
  fit reports `n_responses` (1.1.0: `n.responses`).
- Results of
  [`mlmr()`](https://yelleknek.github.io/DMAR/reference/mlmr.md),
  [`mlmr_mv()`](https://yelleknek.github.io/DMAR/reference/mlmr_mv.md),
  [`correlations_test()`](https://yelleknek.github.io/DMAR/reference/correlations_test.md)
  and
  [`orthogonal_polynomial()`](https://yelleknek.github.io/DMAR/reference/orthogonal_polynomial.md)
  have a first class named for the package, such as `dmar_mlmr`; the
  1.1.0 classes follow, so
  [`inherits()`](https://rdrr.io/r/base/class.html) works.
- Fitted tables carry a result record.
  [`rbind()`](https://rdrr.io/r/base/cbind.html) of two results gives a
  plain data frame, and
  [`dplyr::bind_rows()`](https://dplyr.tidyverse.org/reference/bind_rows.html)
  of DMAR results is refused; stack
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) copies
  instead. Print a table saved by 1.1.0 with
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).
- Whole-number defaults are integers (for example `B = 10000L`).
- The warning class `dmar_nc_F_clamp_search` is gone.
  [`ss_aipe_R2()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2.md)
  and
  [`ss_aipe_omega_squared()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_omega_squared.md)
  warn with `dmar_nc_F_clamp` only when the interval at the returned
  sample size has a lower limit of 0.

### Changed Defaults

- Eta squared and omega squared from a fitted model use Type III sums of
  squares for a full-rank model with an intercept (1.1.0: sequential
  Type I); `ss_type` chooses. Unbalanced factorial designs and ANCOVA
  can give different values.
- [`ss_aipe_R2()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2.md)
  chooses a full-width plan by Monte Carlo simulation;
  `method = "analytic"` gives the analytical plan and `seed` reproduces
  a simulated one.
- Planners for standardized ANCOVA contrasts use analytic mean width and
  simulated assurance, and planners for regression slopes with random
  normal predictors use the exact mean width or assurance of the central
  interval. Plans can change.
- [`ss_aipe_equivalence_r_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_r_sensitivity.md)
  and
  [`ss_aipe_equivalence_smd_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_smd_sensitivity.md)
  simulate the 90% interval; `conf_level = 0.95` gives the 1.1.0
  results.
- [`mr_cv()`](https://yelleknek.github.io/DMAR/reference/mr_cv.md) given
  data returns all seven stopping-rule quantities; `verbose = FALSE`
  gives the three rows of 1.1.0.

### Changed Results

- Ordered-category
  [`fa_confirmatory()`](https://yelleknek.github.io/DMAR/reference/fa_confirmatory.md)
  models, including
  [`cfa_k()`](https://yelleknek.github.io/DMAR/reference/fa_confirmatory.md)
  and [`cfa_2()`](https://yelleknek.github.io/DMAR/reference/cfa_2.md),
  estimate every threshold. Degrees of freedom, robust fit indices and
  standard errors differ from 1.1.0, which held the thresholds at their
  sample values.
- [`measurement_invariance()`](https://yelleknek.github.io/DMAR/reference/measurement_invariance.md)
  for ordered items reports the scaled fit indices at every rung when a
  rung constrains the thresholds, where the robust indices are not
  defined. 1.1.0 could report a robust CFI of 1 for a rung that did not
  fit.
  [`sem_fit_measures()`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md)
  gives `NA` for the robust indices of such a fit.
- `reliability_alpha(estimator = "model_implied")` with
  `ci_method = "mlr"` or `"mlr_logistic"` uses an observed-information
  standard error. The 1.1.0 interval could be too narrow when loadings
  differed.
- [`ci_R2()`](https://yelleknek.github.io/DMAR/reference/ci_R2.md) with
  random predictors finds lower limits below 1e-6 that 1.1.0 placed
  near 1.
  [`ss_aipe_R2()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2.md)
  changes where its search passed such a sample size, and an analytical
  assurance plan with random predictors also checks the upper planning
  interval (R squared .12, three predictors, width .50, assurance .80:
  37 rather than 29).
- With random predictors,
  [`ci_R2()`](https://yelleknek.github.io/DMAR/reference/ci_R2.md),
  [`ci_R()`](https://yelleknek.github.io/DMAR/reference/ci_correlation.md)
  and
  [`plot_R2()`](https://yelleknek.github.io/DMAR/reference/plot_R2.md)
  compute their limits from the exact distribution of the sample R
  squared, and
  [`ss_power_R2()`](https://yelleknek.github.io/DMAR/reference/ss_power_R2.md),
  [`ss_power_R2_change()`](https://yelleknek.github.io/DMAR/reference/ss_power_R2_change.md),
  [`ss_aipe_R2()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2.md)
  and the sensitivity functions that plan with them use it as well,
  where 1.1.0 used a three-moment approximation. Limits move by up to
  .06 with 10 cases and by less than .001 with 50 or more (R squared
  .02, one predictor, 10 cases, 99%: an upper limit of .6125 rather than
  .5552), power by up to .0043, and a planned sample size rarely by more
  than a case (R squared .70, one predictor, power .95: 12 rather than
  11). An analytical assurance plan can move more (R squared .03, one
  predictor, width .20, assurance .99: 204 rather than 148).
- [`ci_nc_F()`](https://yelleknek.github.io/DMAR/reference/ci_nc_F.md)
  and
  [`ci_nc_chisq()`](https://yelleknek.github.io/DMAR/reference/ci_nc_chisq.md)
  invert very small tail probabilities directly, so a limit that 1.1.0
  set to 0 can be positive.
- F quantiles are exact beyond 400,000 degrees of freedom, where R’s
  [`qf()`](https://rdrr.io/r/stats/Fdist.html) approximates. The Feldt
  intervals of
  [`reliability_alpha()`](https://yelleknek.github.io/DMAR/reference/reliability_alpha.md),
  [`reliability_kr20()`](https://yelleknek.github.io/DMAR/reference/reliability_kr20.md)
  and
  [`reliability_omega()`](https://yelleknek.github.io/DMAR/reference/reliability_omega.md),
  and the [`icc()`](https://yelleknek.github.io/DMAR/reference/icc.md)
  intervals, were too narrow in 1.1.0 once an error df passed 400,000:
  with five items (N of 100,002 or more) a 95% Feldt interval covered
  .920, and alpha .80 with N = 150,001 had \[.79857, .80143\] rather
  than \[.79840, .80160\].
  [`variance_components_mls()`](https://yelleknek.github.io/DMAR/reference/variance_components_mls.md),
  [`cv_f()`](https://yelleknek.github.io/DMAR/reference/cv_f.md),
  [`cv_bonferroni_f()`](https://yelleknek.github.io/DMAR/reference/cv_bonferroni_f.md)
  and
  [`convert_chisq_F()`](https://yelleknek.github.io/DMAR/reference/convert_F_chisq.md)
  change there as well.
- [`icc()`](https://yelleknek.github.io/DMAR/reference/icc.md),
  [`anova_within()`](https://yelleknek.github.io/DMAR/reference/anova_within.md),
  [`mauchly_test()`](https://yelleknek.github.io/DMAR/reference/mauchly_test.md)
  and
  [`epsilon_corrections()`](https://yelleknek.github.io/DMAR/reference/epsilon_corrections.md)
  report scores with no error variation at their limits, with a
  `dmar_error_variance_zero` warning, where 1.1.0 reported values made
  of rounding error.
- The Bayesian *t* functions compute the posterior on a grid over its
  mass. Summaries move near the fourth decimal at moderate N and more at
  large N, and Bayes factors for narrow posteriors are corrected.
- [`ss_aipe_cliff_delta()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cliff_delta.md)
  gives each group at least two observations.
- The R squared sensitivity functions with fixed predictors generate the
  requested population effect, and
  [`ss_aipe_R2_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2_sensitivity.md)
  summarizes the replications that returned both limits. Seeded
  fixed-design results change.
- Parallel cluster-randomized simulations and bootstrap imputations use
  one L’Ecuyer-CMRG stream per replication. Seeded results differ from
  1.1.0 and now agree across serial, forked and socket runs.
- `diagnosis_agreement` matches Table 1 of Cohen (1968); 1.1.0
  interchanged the judges, which changes rater margins and directional
  comparisons.
- Calls that stopped with an unclassed error in 1.1.0 now return a
  result
  ([`ss_aipe_c()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_c.md),
  [`ss_aipe_c_ancova()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_c_ancova.md)
  and
  [`ss_aipe_smd()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_smd.md)
  for wide targets; `reliability_omega_categorical(missing = "mi")`
  without an interval) or a classed refusal
  ([`ci_R2()`](https://yelleknek.github.io/DMAR/reference/ci_R2.md) for
  inputs with no interval,
  [`cfa_1()`](https://yelleknek.github.io/DMAR/reference/cfa_1.md) with
  ordered items,
  [`mlmr()`](https://yelleknek.github.io/DMAR/reference/mlmr.md) and
  [`mlmr_mv()`](https://yelleknek.github.io/DMAR/reference/mlmr_mv.md)
  when standard errors cannot be computed).
  [`sem_information_criteria()`](https://yelleknek.github.io/DMAR/reference/sem_information_criteria.md)
  and
  [`compare_sem()`](https://yelleknek.github.io/DMAR/reference/compare_sem.md)
  refuse IBIC and SPBIC for a parameter held at a bound, and
  [`fraction_missing_information()`](https://yelleknek.github.io/DMAR/reference/fraction_missing_information.md)
  refuses a fit on an active inequality bound.
- A sample size, standard error or within-group sum of squares of zero
  or below, and a negative standard deviation or error variance, are
  refused by name in
  [`ci_c()`](https://yelleknek.github.io/DMAR/reference/ci_c.md),
  [`ci_sc()`](https://yelleknek.github.io/DMAR/reference/ci_sc.md),
  [`ci_c_ancova()`](https://yelleknek.github.io/DMAR/reference/ci_c_ancova.md),
  [`ci_c_ancova_bp()`](https://yelleknek.github.io/DMAR/reference/ci_c_ancova_bp.md),
  [`ci_sc_ancova()`](https://yelleknek.github.io/DMAR/reference/ci_sc_ancova.md),
  [`ci_reg_coef()`](https://yelleknek.github.io/DMAR/reference/ci_reg_coef.md),
  [`ci_src()`](https://yelleknek.github.io/DMAR/reference/ci_src.md),
  [`ci_smd()`](https://yelleknek.github.io/DMAR/reference/ci_smd.md),
  [`ci_smd_c()`](https://yelleknek.github.io/DMAR/reference/ci_smd_c.md),
  [`smd()`](https://yelleknek.github.io/DMAR/reference/smd.md),
  [`smd_c()`](https://yelleknek.github.io/DMAR/reference/smd_c.md),
  [`expected_R2()`](https://yelleknek.github.io/DMAR/reference/expected_R2.md),
  [`var_R2()`](https://yelleknek.github.io/DMAR/reference/var_R2.md),
  [`signal_to_noise_R2()`](https://yelleknek.github.io/DMAR/reference/signal_to_noise_R2.md),
  [`ss_aipe_pcm()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_pcm.md),
  [`ss_power_pcm()`](https://yelleknek.github.io/DMAR/reference/ss_power_pcm.md)
  and
  [`ss_power_reg_coef()`](https://yelleknek.github.io/DMAR/reference/ss_power_reg_coef.md).
  1.1.0 computed with some of them, and could return reversed or
  infinite limits.
- The table of `correlations_test(format = "latex")` escapes the percent
  sign in its caption, which kept the 1.1.0 table from compiling.
