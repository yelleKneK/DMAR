# Ordinal ULS Fit and Polychoric Residual Intervals

Estimates the population RMSEA for an ordinal model fitted with
unweighted least squares, using Lai's bias correction and Wald interval
on the discrepancy scale. Reports fitted residuals for the latent
response correlations with their first-order uncertainty. The example
requires the suggested package lavaan.

## Usage

``` r
sem_fit_ordinal(fit, conf_level = 0.95)
```

## Arguments

- fit:

  A converged, identified, single-group lavaan ULS fit on complete
  observations. All observed variables must be ordered and all
  thresholds freely estimated. No equality constraints, exogenous
  covariates or sampling weights are supported.

- conf_level:

  Confidence level for the RMSEA interval and each pointwise residual
  interval. Defaults to 0.95.

## Value

A table with `estimate`, `ci_lower`, `ci_upper`, `df`, `N`, the
`raw_discrepancy`, its estimated `bias`, and its `discrepancy_se`. The
`residuals` attribute contains one row per observed item pair.

## Details

The target is the square root of the minimized population ULS
discrepancy per degree of freedom for the latent response correlations.
The curvature of the fitted discrepancy and the joint covariance of
sample thresholds and polychoric correlations give its second-order bias
correction. The Wald interval on the discrepancy scale uses the gradient
at the observed moments. Negative endpoints and estimates are truncated
to zero before the square-root transform. Wald inference is first-order
and can be unstable near exact fit or sparse categories.

Residual uncertainty includes estimation of all free model parameters.
The residual table includes two-sided tests of zero residual and their
Holm adjustments across item pairs. Saturated threshold moments are
included in the propagation of uncertainty. The intervals are pointwise.

## References

Lai, K. (2020). Correct point estimator and confidence interval for
RMSEA given categorical data. *Structural Equation Modeling, 27*,
678–695.
[doi:10.1080/10705511.2019.1687302](https://doi.org/10.1080/10705511.2019.1687302)

## See also

[`sem_fit_measures`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md),
[`sem_local_fit`](https://yelleknek.github.io/DMAR/reference/sem_local_fit.md)

## Examples

``` r
items <- lavaan::HolzingerSwineford1939[paste0("x", 1:6)]
items[] <- lapply(items, function(x) ordered(x > stats::median(x)))
model <- "a =~ x1+x2+x3; b =~ x4+x5+x6"
fit <- lavaan::cfa(model, items, ordered = names(items), estimator = "ULS")
sem_fit_ordinal(fit)
#>  term      estimate ci_lower ci_upper df N   raw_discrepancy bias 
#>  rmsea_uls 0.060    0.000    0.107    8  301 0.058           0.030
#>  discrepancy_se
#>  0.032         
#> 
#> Confidence level: 95%
```
