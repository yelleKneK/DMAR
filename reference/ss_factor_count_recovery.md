# Plan a Study for Recovery of a Factor Count

Generate jointly normal factors with correlation matrix `phi` and
independent normal item residuals. Residual variances set each item
variance to one. Optional thresholds discretize the item responses. Each
generated study is analyzed by
[`factor_count`](https://yelleknek.github.io/DMAR/reference/factor_count.md)
with ML for continuous items or WLSMV for ordered items. The design
specifies a generating model; unmodeled population error and missingness
are outside this simulation. The example requires the suggested package
lavaan.

## Usage

``` r
ss_factor_count_recovery(
  loadings,
  N,
  phi = NULL,
  thresholds = NULL,
  max_factors = NULL,
  rules = NULL,
  replications = 200L,
  G = 200L,
  conf_level = 0.95,
  seed = NULL,
  progress = NULL,
  communality = "ml"
)
```

## Arguments

- loadings:

  Numeric matrix of standardized population pattern coefficients, one
  row per item and one column per factor.

- N:

  Integer vector of candidate sample sizes.

- phi:

  Positive-definite population factor correlation matrix, in the order
  of the loading columns. Defaults to independent factors.

- thresholds:

  Optional list of strictly increasing finite normal thresholds for each
  item, in loading-row order. Each item has one more category than
  threshold.

- max_factors:

  Largest candidate count. Defaults to one beyond the population count
  when identified. At least two counts must be estimable.

- rules:

  Character vector of decision rules. `"bic"` picks the unique smallest
  BIC, `"rmsea_change"` the last count with an adjacent reduction of at
  least .015 (one when none qualifies). `"finch_rmsea"` evaluates
  successive adjacent reductions and stops at the first one smaller than
  .015, retaining the preceding count (Finch, 2020). An unavailable
  comparison before that stop gives an unavailable decision.
  `"parallel_analysis"` uses DMAR's 95th-percentile common-factor
  reference count. `"bic_and_pa"` requires agreement of BIC and parallel
  analysis. Continuous defaults are BIC and RMSEA change. The ordinal
  default is RMSEA change. BIC requires likelihood fits. The BIC and
  last-gain rules require proper fits and defined criteria for all
  candidates. A disagreement or unavailable decision counts as a failure
  to recover the generating count.

- replications:

  Number of independent simulated studies per N.

- G:

  Reference datasets per parallel analysis, when requested.

- conf_level:

  Confidence level for the Wilson intervals describing Monte Carlo
  uncertainty.

- seed:

  Optional seed. An explicit seed restores the caller's RNG.

- progress:

  Optional callback of attempted studies and total studies.

- communality:

  Reduction applied to both observed and reference correlation matrices.
  `"ml"` (default) uses communalities from a one-factor maximum
  likelihood fit. `"smc"` uses the squared multiple correlation of each
  item with all other items.

## Value

A [`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
with unconditional recovery probabilities, Monte Carlo standard errors
and Wilson limits for each candidate N and rule. `evaluable` counts
defined decisions. `decisions` records each simulated study, including
unavailable decisions and fit diagnostics. The `design` attribute
records the generating structure and simulation settings.

## References

Finch, W. H. (2020). Using fit statistic differences to determine the
optimal number of factors to retain in an exploratory factor analysis.
Educational and Psychological Measurement, 80, 217-241.
[doi:10.1177/0013164419865769](https://doi.org/10.1177/0013164419865769)
.

## Examples

``` r
L <- kronecker(diag(2), matrix(.7, nrow = 3))
# Two studies illustrate the returned counts. A planning run needs
# enough replications for the desired Monte Carlo precision.
ss_factor_count_recovery(L, N = 100L, max_factors = 2L, replications = 2L)
#>  N   rule         attempted evaluable recovered probability mc_se ci_lower
#>  100 bic          2.000     2         2         1           0.000 0.342   
#>  100 rmsea_change 2.000     2         2         1           0.000 0.342   
#>  ci_upper
#>  1.000   
#>  1.000   
#> 
#> Confidence level: 95%
```
