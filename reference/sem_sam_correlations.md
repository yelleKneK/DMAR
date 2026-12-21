# Local SAM Correlations Among Constructs and Observed Criteria

Fits one measurement block per factor, fixes each observed criterion's
measurement error to zero, and estimates all variances and covariances
in a saturated structural model. The resulting correlations describe
associations among the factors and the criteria on their observed
scales.

## Usage

``` r
sem_sam_correlations(
  data,
  factors,
  criteria = character(),
  estimator = "ML",
  conf_level = 0.95,
  gamma_unbiased = TRUE
)
```

## Arguments

- data:

  Data frame of complete continuous observations on selected variables.
  Cases with missing selected variables are refused.

- factors:

  Named list of at least two disjoint factor item sets, each containing
  at least three items. The first listed item is the marker specifying
  the positive factor direction.

- criteria:

  Optional character vector of distinct observed criteria or covariates.
  Their observed scales enter without correction for measurement error.
  Omit this argument to compare factors alone.

- estimator:

  `"ML"` (default) with normal-theory `"twostep"` errors, or `"MLR"`
  with `"twostep.robust"` errors. Both use local ML mapping and the ML
  measurement estimators; the covariance assumptions for inference
  differ. Numerical optimization versus an analytic solution does not
  determine which SE is appropriate.

- conf_level:

  Nominal confidence level, default 0.95. A numeric level must be
  greater than 0 and less than 1.

- gamma_unbiased:

  Logical, default `TRUE`. For robust inference, use lavaan's
  finite-sample unbiased moment-covariance correction. `FALSE` uses the
  empirical moment covariance (HC0 convention).

## Value

A data frame with `lhs`, `rhs`, `estimate`, `se` on the correlation
scale, and `ci_lower` and `ci_upper`. Attributes retain the structural
correlation matrix, the underlying fit, and the requested SAM estimation
method.

## Details

The method is the complete-data local SAM in
[`sem_sam`](https://yelleknek.github.io/DMAR/reference/sem_sam.md). The
delta method for each correlation uses its covariance and both marginal
variances from the structural step and their joint two-step sampling
covariance. This parameterization avoids requiring covariance cells
connecting the two stages. Confidence limits use the Fisher
transformation and are pointwise.

## Examples

``` r
blocks <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6))
sem_sam_correlations(lavaan::HolzingerSwineford1939, blocks, "ageyr")
#>  lhs     rhs     estimate se    ci_lower ci_upper
#>  visual  textual 0.388    0.068 0.248    0.513   
#>  visual  ageyr   -0.009   0.071 -0.147   0.130   
#>  textual ageyr   -0.235   0.058 -0.346   -0.119  
#> 
#> Confidence level: 95%
```
