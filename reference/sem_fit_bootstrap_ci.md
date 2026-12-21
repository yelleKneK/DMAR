# Transformed Bootstrap Intervals for SEM Fit

Forms percentile intervals for RMSEA and CFI from the Yuan, Hayashi, and
Yanagihara transformed-case bootstrap studied by Zhang and Savalei. The
data transformation imposes a bias-adjusted discrepancy before
resampling. Both indices are recomputed on each fitted bootstrap draw. A
second method inverts an equal-tail CFI test for two pairs of
indicators. The example requires the suggested package lavaan.

## Usage

``` r
sem_fit_bootstrap_ci(
  fit,
  B = 1000L,
  conf_level = 0.95,
  seed = NULL,
  method = c("yhy", "inverse_cfi")
)
```

## Arguments

- fit:

  A regular, single-group continuous normal-theory ML covariance model
  fitted to complete independent raw observations.

- B:

  Number of attempted transformed bootstrap samples.

- conf_level:

  Pointwise interval confidence level, default 0.95.

- seed:

  Optional integer seed. The caller's RNG is restored.

- method:

  Use `"yhy"` for transformed percentiles or `"inverse_cfi"` for a
  model-specific inverted CFI test.

## Value

A table with RMSEA and CFI for YHY, or CFI alone for the inverse test,
with the requested interval endpoints. The `bootstrap` attribute counts
attempted and returned draws.

## Details

For `"inverse_cfi"`, supply a single-group Wishart ML covariance model
with four observed variables, four free variances and two free
covariances joining disjoint pairs. Cases must be complete and
independent. The model-specific population CFI is one minus the ratio of
the target to the independence-model ML discrepancy. Standardize the
observations and construct covariance populations between and beyond the
fitted and observed correlations, within the positive-definite domain.
In each resample, refit the target and baseline by retaining its two
within-pair covariance blocks or its variances, respectively. The signed
ratio of their degrees-of-freedom-adjusted chi-square statistics is
evaluated on both the original and resampled data. Its equal-tail
quantiles (type 5) are inverted, and the endpoints are mapped to
population CFI. This interval pertains to the specified pairs and
baseline. A nonpositive adjusted baseline prevents estimation of the
test statistic. The bootstrap attribute gives the usable counts at each
evaluated population, the smallest usable count, and whether the
interval formed. An empty or unresolved test inversion has missing
limits. The point estimate is the usual sample CFI. For two pairs with
within-pair correlations .5, N = 300 and between-pair correlations .06
or .18, 95 200 studies per design under normal or centered lognormal
innovations. At the exact-fit boundary, five normal and one lognormal
study in 200 gave an empty confidence set.

For `"yhy"`, the transformed distribution is that implemented by
`lavaan::bootstrapLavaan(type = "yuan")`. Extreme nonnormality,
near-exact fit and inadmissible estimates affect coverage. Each reported
interval conditions on draws with a proper fit and both indices finite.
In a four-variable, two-block simulation at N = 300 with 150 samples per
design, nominal 95 data and .900 for skewed data. Corresponding CFI
coverage at .907 was .940 and .920. See the study design before
generalizing these rates.

## References

Zhang, X., & Savalei, V. (2016). Bootstrapping confidence intervals for
fit indexes in structural equation modeling. *Structural Equation
Modeling, 23*, 392–408.
[doi:10.1080/10705511.2015.1118692](https://doi.org/10.1080/10705511.2015.1118692)
Cheng, C., & Wu, H. (2017). Confidence intervals of fit indexes by
inverting a bootstrap test. *Structural Equation Modeling, 24*, 870–880.
[doi:10.1080/10705511.2017.1333432](https://doi.org/10.1080/10705511.2017.1333432)

## See also

[`sem_fit_measures`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md)

## Examples

``` r
# Covariances between the two pairs of indicators are restricted to zero.
fit <- lavaan::sem("x1 ~~ x2; x4 ~~ x5", lavaan::HolzingerSwineford1939)
sem_fit_bootstrap_ci(fit, B = 100, conf_level = 0.80, seed = 23)
#>  term  estimate ci_lower ci_upper
#>  rmsea 0.188    0.144    0.223   
#>  cfi   0.859    0.813    0.911   
#> 
#> Confidence level: 80%
#> 
#> Bootstrap: 100 replications attempted, 100 returned a value
```
