# Compare Standardized Loadings Across Standalone and Joint Factor Models

Fit each construct on its own and all constructs together, allowing the
factors to correlate. Report the change in each fully standardized
loading from its standalone fit to its joint fit, the measurement
coefficients for each construct, and the associations between
constructs. The example requires the suggested package lavaan.

## Usage

``` r
fa_compare_loadings(
  data,
  factors,
  ci_method = c("none", "percentile"),
  B = 1000L,
  conf_level = 0.95,
  seed = NULL,
  progress = NULL,
  compare_efa = FALSE,
  correlation_cut = NULL,
  missing = "complete"
)
```

## Arguments

- data:

  Data frame of independent cases with continuous numeric items. Other
  columns have no bearing on the sample.

- factors:

  Named list of at least two disjoint sets of at least three item names.
  Factor and item names must be distinct, syntactic R names. The first
  item in each set fixes its factor's positive orientation.

- ci_method:

  Use `"none"` for estimates or `"percentile"` for pointwise paired
  case-bootstrap intervals for the loadings, their differences, the
  reliability and AVE estimates, and factor correlations.

- B:

  Number of attempted bootstrap resamples. Default 1000.

- conf_level:

  Nominal confidence level. Default 0.95.

- seed:

  Optional whole-number seed. A supplied seed preserves the caller's
  random number stream.

- progress:

  Optional callback accepting attempted and requested counts. Returning
  `FALSE` raises `dmar_bootstrap_cancelled`.

- compare_efa:

  Logical. If TRUE, compare the joint model with ML EFA of the same
  factor count on the same observations.

- correlation_cut:

  Optional positive absolute correlation bound at most one. Test each
  factor pair against this specified magnitude.

- missing:

  Use `"complete"` for the common complete cases or `"fiml"` for
  observed-data normal maximum likelihood with free intercepts. Each
  FIML fit retains cases observed on any of its items. Each bootstrap
  draw resamples all supplied people with their response patterns,
  including empty records. Inference uses draws in which all models have
  an admissible fit. Each block must itself satisfy ignorable
  missingness. A response depending on a variable omitted from a
  standalone block can invalidate its comparison with the joint fit.
  Under FIML, HTMT and the optional restriction tests are unavailable.

## Value

A list with item-level `loadings` (standalone and joint standardized
loadings, their difference and interval limits), `model_fit` (fit,
sample size, degrees of freedom and status for each model),
`coefficients` (omega, AVE and H by model and factor), `discriminant`
(oriented joint correlations, interval limits, HTMT and the two AVE
comparisons), and `fits` (the fitted lavaan objects). The remaining
components give original `rows_used`, the `sample` summary (including
`rows_by_fit` under FIML), the `orientation` mapping, `settings`, and
`bootstrap` counts, failure reasons, and interval qualifications.
Optional likelihood-ratio tests appear in `restriction_tests`, one row
per comparison.

## Details

Each fit uses maximum likelihood and diagonal item residuals. The joint
model fixes cross-loadings to zero. An admissible three-item standalone
model has zero degrees of freedom. Its fit cannot test the one-factor
restriction. The changes describe sensitivity to model specification. A
change alone cannot diagnose its cause.

Each draw fits all models to one resample. Only draws with admissible
solutions in every fit enter the percentiles. These approximate,
pointwise intervals can have poor coverage when the data are sparse or
many solutions are inadmissible. When many draws are inadmissible, the
percentiles describe only the resamples with admissible fits, not the
whole sampling distribution. When more than half are inadmissible, no
interval is reported. Under weak measurement this can happen in a large
share of studies. See
[`dmar_bootstrap`](https://yelleknek.github.io/DMAR/reference/dmar_bootstrap.md).
Omega uses the model-implied variance of the unit-weighted sum on the
original item scales. AVE is the mean squared standardized loading.
Hancock and Mueller's H weights indicators for maximal reliability. The
Fornell–Larcker comparison is made separately for each construct against
the squared joint factor correlation. The HTMT statistic uses absolute
observed item correlations on the same complete cases. The optional
CFA-versus-EFA likelihood-ratio test assesses simple structure among
models with the same number of factors. For the optional chi-square(cut)
procedure of Rönkkö and Cho (2022), a magnitude already at or above the
supplied cut gives statistic zero. Otherwise, the focal covariance of
unit-variance factors is fixed at the signed bound. Each pair receives
the ordinary one-df chi-square reference used by the authors, without
multiplicity adjustment. At the unit boundary this is a conservative
reference for a one-sided claim. A cut of one tests a single common
factor for two constructs. With additional factors that null also
constrains correlations to the other constructs, so the single-pair test
is unavailable. A failed or inadmissible optional fit is recorded.

## References

Fornell, C., & Larcker, D. F. (1981). Evaluating structural equation
models with unobservable variables and measurement error. *Journal of
Marketing Research, 18*(1), 39–50.
[doi:10.1177/002224378101800104](https://doi.org/10.1177/002224378101800104)

Hancock, G. R., & Mueller, R. O. (2001). Rethinking construct
reliability within latent variable systems. In R. Cudeck, S. du Toit, &
D. Sörbom (Eds.), *Structural equation modeling: Present and future*
(pp. 195–216). Scientific Software International.

Henseler, J., Ringle, C. M., & Sarstedt, M. (2015). A new criterion for
assessing discriminant validity in variance-based structural equation
modeling. *Journal of the Academy of Marketing Science, 43*, 115–135.
[doi:10.1007/s11747-014-0403-8](https://doi.org/10.1007/s11747-014-0403-8)

Rönkkö, M., & Cho, E. (2022). An updated guideline for assessing
discriminant validity. *Organizational Research Methods, 25*(1), 6–47.
[doi:10.1177/1094428120968614](https://doi.org/10.1177/1094428120968614)

## See also

[`fa_confirmatory`](https://yelleknek.github.io/DMAR/reference/fa_confirmatory.md),
[`htmt`](https://yelleknek.github.io/DMAR/reference/htmt.md),
[`fa_compare_correlations`](https://yelleknek.github.io/DMAR/reference/fa_compare_correlations.md),
[`sem_between_construct_test`](https://yelleknek.github.io/DMAR/reference/sem_between_construct_test.md)

Other multivariate and latent variable methods:
[`average_variance_extracted()`](https://yelleknek.github.io/DMAR/reference/average_variance_extracted.md),
[`bifactor_indices()`](https://yelleknek.github.io/DMAR/reference/bifactor_indices.md),
[`cfa_1()`](https://yelleknek.github.io/DMAR/reference/cfa_1.md),
[`cfa_2()`](https://yelleknek.github.io/DMAR/reference/cfa_2.md),
[`ci_bifactor_indices()`](https://yelleknek.github.io/DMAR/reference/ci_bifactor_indices.md),
[`ci_eigenvalue()`](https://yelleknek.github.io/DMAR/reference/ci_eigenvalue.md),
[`common_method_adjusted_r()`](https://yelleknek.github.io/DMAR/reference/common_method_adjusted_r.md),
[`common_method_marker()`](https://yelleknek.github.io/DMAR/reference/common_method_marker.md),
[`common_method_single_factor()`](https://yelleknek.github.io/DMAR/reference/common_method_single_factor.md),
[`compare_sem()`](https://yelleknek.github.io/DMAR/reference/compare_sem.md),
[`cov_sem()`](https://yelleknek.github.io/DMAR/reference/cov_sem.md),
[`dmacs()`](https://yelleknek.github.io/DMAR/reference/dmacs.md),
[`ecvi()`](https://yelleknek.github.io/DMAR/reference/ecvi.md),
[`equivalence_rmsea()`](https://yelleknek.github.io/DMAR/reference/equivalence_rmsea.md),
[`fa_bifactor()`](https://yelleknek.github.io/DMAR/reference/fa_bifactor.md),
[`fa_confirmatory()`](https://yelleknek.github.io/DMAR/reference/fa_confirmatory.md),
[`fa_exploratory()`](https://yelleknek.github.io/DMAR/reference/fa_exploratory.md),
[`fa_second_order()`](https://yelleknek.github.io/DMAR/reference/fa_second_order.md),
[`factor_congruence()`](https://yelleknek.github.io/DMAR/reference/factor_congruence.md),
[`factor_count()`](https://yelleknek.github.io/DMAR/reference/factor_count.md),
[`factor_scores()`](https://yelleknek.github.io/DMAR/reference/factor_scores.md),
[`htmt()`](https://yelleknek.github.io/DMAR/reference/htmt.md),
[`irt_grm()`](https://yelleknek.github.io/DMAR/reference/irt_grm.md),
[`irt_information()`](https://yelleknek.github.io/DMAR/reference/irt_information.md),
[`measurement_alignment()`](https://yelleknek.github.io/DMAR/reference/measurement_alignment.md),
[`measurement_invariance()`](https://yelleknek.github.io/DMAR/reference/measurement_invariance.md),
[`parallel_analysis()`](https://yelleknek.github.io/DMAR/reference/parallel_analysis.md),
[`procrustes_phi()`](https://yelleknek.github.io/DMAR/reference/procrustes_phi.md),
[`sem_exact_fit_bootstrap()`](https://yelleknek.github.io/DMAR/reference/sem_exact_fit_bootstrap.md),
[`sem_fiml_information()`](https://yelleknek.github.io/DMAR/reference/sem_fiml_information.md),
[`sem_fit_measures()`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md),
[`sem_information_criteria()`](https://yelleknek.github.io/DMAR/reference/sem_information_criteria.md),
[`sem_residual_fit()`](https://yelleknek.github.io/DMAR/reference/sem_residual_fit.md),
[`sem_sam()`](https://yelleknek.github.io/DMAR/reference/sem_sam.md),
[`simple_structure()`](https://yelleknek.github.io/DMAR/reference/simple_structure.md)

## Examples

``` r
sets <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6))
result <- fa_compare_loadings(lavaan::HolzingerSwineford1939, sets)
result$loadings
#>    factor item loading_alone loading_joint   difference ci_lower ci_upper
#> 1  visual   x1     0.6209312     0.7778857  0.156954508       NA       NA
#> 2  visual   x2     0.4788703     0.4311030 -0.047767294       NA       NA
#> 3  visual   x3     0.7096890     0.5684471 -0.141241832       NA       NA
#> 4 textual   x4     0.8470011     0.8523434  0.005342285       NA       NA
#> 5 textual   x5     0.8656071     0.8542099 -0.011397268       NA       NA
#> 6 textual   x6     0.8317348     0.8380666  0.006331800       NA       NA
#>   loading_alone_ci_upper loading_alone_ci_lower loading_joint_ci_upper
#> 1                     NA                     NA                     NA
#> 2                     NA                     NA                     NA
#> 3                     NA                     NA                     NA
#> 4                     NA                     NA                     NA
#> 5                     NA                     NA                     NA
#> 6                     NA                     NA                     NA
#>   loading_joint_ci_lower
#> 1                     NA
#> 2                     NA
#> 3                     NA
#> 4                     NA
#> 5                     NA
#> 6                     NA
result$coefficients
#>    model  factor  term  estimate ci_lower ci_upper
#> 1  alone  visual omega 0.6325532       NA       NA
#> 2  alone  visual   ave 0.3728436       NA       NA
#> 3  alone  visual     H 0.6598382       NA       NA
#> 4  alone textual omega 0.8858809       NA       NA
#> 5  alone textual   ave 0.7194897       NA       NA
#> 6  alone textual     H 0.8859959       NA       NA
#> 7  joint  visual omega 0.6259288       NA       NA
#> 8  joint  visual   ave 0.3713627       NA       NA
#> 9  joint  visual     H 0.6911668       NA       NA
#> 10 joint textual omega 0.8851161       NA       NA
#> 11 joint textual   ave 0.7195064       NA       NA
#> 12 joint textual     H 0.8852569       NA       NA
result$discriminant
#>   factor_1 factor_2 correlation ci_lower ci_upper     htmt htmt_diagnostic
#> 1   visual  textual   0.4606287       NA       NA 0.424323                
#>       ave_1     ave_2 shared_variance ave_1_exceeds_shared ave_2_exceeds_shared
#> 1 0.3713627 0.7195064       0.2121788                 TRUE                 TRUE
```
