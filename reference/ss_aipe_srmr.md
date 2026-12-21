# Plan Sample Size for Accuracy in Estimating the Population SRMR

At each candidate sample size, simulate independent complete studies
from a specified population covariance matrix, refit the analysis model,
and run
[`sem_residual_fit`](https://yelleknek.github.io/DMAR/reference/sem_residual_fit.md).
The interval whose width is planned is its normal-reference interval
centered on the unbiased estimator of covariance SRMR (Maydeu-Olivares,
2017). The example requires the suggested package lavaan.

## Usage

``` r
ss_aipe_srmr(
  model,
  true_cov_matrix,
  width,
  N,
  assurance = NULL,
  distribution = c("normal", "t"),
  df_t = 8,
  conf_level = 0.9,
  G = 200L,
  seed = NULL,
  progress = NULL,
  estimator = NULL
)
```

## Arguments

- model:

  Character lavaan syntax for the analysis model on the variables in
  `true_cov_matrix`. The fitted model must have positive degrees of
  freedom. Observed predictors are random. All responses have population
  mean zero; the target is covariance misfit.

- true_cov_matrix:

  Named positive-definite population covariance matrix. It can be
  obtained from
  [`cov_sem`](https://yelleknek.github.io/DMAR/reference/cov_sem.md). A
  separate fit of the analysis model to this matrix gives the population
  SRMR against which the generated intervals are checked.

- width:

  Positive target for the full width (upper minus lower) of the SRMR
  interval.

- N:

  Integer candidate sample sizes greater than the variable count. The
  selected sample size is the smallest evaluated value meeting the
  stated criterion. Supply a scientifically relevant grid.

- assurance:

  Optional probability in (0, 1). When supplied, the observed proportion
  of all attempted studies yielding a usable interval no wider than
  `width` must attain this level. Otherwise the criterion is mean
  interval width among usable studies. Both the number of usable studies
  and the precision of this conditional mean accompany that criterion.

- distribution:

  Joint population distribution. `"normal"` uses Gaussian responses.
  `"t"` uses an elliptical multivariate Student distribution.

- df_t:

  Degrees of freedom of the Student population, greater than four for
  finite fourth moments. Its scale is adjusted so `true_cov_matrix` is
  the covariance matrix.

- conf_level:

  Nominal confidence level of the residual interval, default 0.90 as in
  [`sem_residual_fit`](https://yelleknek.github.io/DMAR/reference/sem_residual_fit.md).

- G:

  Number of independently generated studies per sample size. Increase it
  for a precise planning decision.

- seed:

  Optional local random seed. A supplied seed preserves the calling
  session's random-number state.

- progress:

  Optional callback `progress(done, total)` after each attempted study.
  Returning `FALSE` cancels the run.

- estimator:

  Raw-study analysis estimator. `"ML"` uses normal-theory residual
  inference; `"MLR"` uses fourth moments estimated from the raw
  responses. The default selects ML when planning normal responses and
  MLR for Student responses. The sensitivity function inherits the
  plan's estimator unless changed explicitly, so a population change can
  be examined on its own.

## Value

A [`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
with one row per candidate N. It reports the population SRMR, mean
width, its Monte Carlo standard error, usable/failed counts, width
assurance and its 95 percent Wilson Monte Carlo interval, and coverage
conditional on a usable interval with its corresponding Wilson interval.
Unconditional coverage counts usable intervals covering the target among
all attempts. The `selected_N` attribute is the smallest candidate
meeting the empirical criterion or `NA_integer_`. Selection uses
estimates with Monte Carlo error. The `studies` attribute keeps one row
per attempt with its estimate, limits, status and diagnostic. `design`
records the population and analysis settings.

## Details

Coverage and width are distinct operating characteristics. When the
population SRMR is zero the unbiased estimate can be at a boundary. The
actual limits from
[`sem_residual_fit()`](https://yelleknek.github.io/DMAR/reference/sem_residual_fit.md)
are used, including finite negative lower limits. Normal and Student
populations here are symmetric and complete; studies with clustering,
missing values, skew, ordinal responses or multiple groups require a
different simulation design. Sample sizes near a selection boundary
benefit from independent replication using
[`ss_aipe_srmr_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_srmr_sensitivity.md).
In eight controlled simulations with one omitted residual covariance,
independent validation at the selected N gave 83 to 92 percent coverage
for a nominal 90 percent interval (100 studies per design). With six
equally loading items, N = 200 and zero population SRMR, 94 of 120
Gaussian/ML intervals covered; the limit at zero warrants a separate
check in a design that anticipates exact fit.

## References

Maydeu-Olivares, A. (2017). Assessing the size of model misfit in
structural equation models. *Psychometrika, 82*, 533–558.
[doi:10.1007/s11336-016-9552-7](https://doi.org/10.1007/s11336-016-9552-7)
.

## Examples

``` r
V <- matrix(.35, 4, 4)
diag(V) <- 1
dimnames(V) <- list(letters[1:4], letters[1:4])
# Two draws illustrate the output. A design decision needs many more.
ss_aipe_srmr("f =~ a + b + c + d", V, width = .12, N = 150, G = 2)
#>  N   population_srmr attempted usable failed mean_width mean_width_mcse narrow
#>  150 0.000           2         2      0      0.070      0.009           2     
#>  width_assurance assurance_mc_lower assurance_mc_upper covered coverage
#>  1.000           0.342              1.000              1       0.500   
#>  coverage_mc_lower coverage_mc_upper unconditional_coverage
#>  0.095             0.905             0.500                 
```
