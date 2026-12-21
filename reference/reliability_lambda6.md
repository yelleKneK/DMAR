# Guttman's Lambda Six for a Unit Weighted Sum

Estimate Guttman's sixth lower bound using the error remaining after the
other items jointly predict each item by linear least squares.

## Usage

``` r
reliability_lambda6(
  data = NULL,
  S = NULL,
  N = NULL,
  ci_method = NULL,
  conf_level = 0.95,
  B = 2000L,
  seed = NULL,
  progress = NULL
)
```

## Arguments

- data:

  Matrix or data frame of item scores with one independent respondent
  per row. Supply numeric or logical items in their scored direction.
  The analysis uses the rows complete on every selected item.

- S:

  Alternatively, a sample covariance matrix on the same cases for all
  entries, with the usual divisor N minus one. Supplying a correlation
  matrix estimates reliability for the sum of standardized items.

- N:

  Number of respondents represented by `S`.

- ci_method:

  Case-bootstrap percentile interval for raw data by default, or
  `"none"` for a point estimate. Summary input defaults to `"none"`.
  Explicit `"bca"` requests a bias-corrected and accelerated interval
  from raw data.

- conf_level:

  Nominal confidence level, default 0.95.

- B:

  Number of attempted resamples. The default is 2000.

- seed:

  Optional integer seed for a reproducible interval.

- progress:

  Optional callback receiving attempted and total resamples.

## Value

A fitted table containing the coefficient, estimate, interval, N and
item count. The `rows_used` attribute identifies complete raw-data rows.
The `bootstrap` attribute records resampling diagnostics when an
interval is requested.

## Details

Each item's residual variance is the reciprocal of its matching diagonal
entry in the inverse covariance matrix. Subtracting their sum divided by
the total-score variance from one gives lambda six. The population
lower-bound interpretation assumes mutually uncorrelated item errors
uncorrelated with true scores. Sample estimates can be negative. A
singular or numerically unresolved item correlation matrix is refused.
In small samples, using many predictors can leave too little item error
variance and overestimate the population coefficient. Case-bootstrap
limits are approximate and can be unstable when many resamples are
singular.

## References

Guttman, L. (1945). A basis for analyzing test-retest reliability.
*Psychometrika, 10*, 255–282.
[doi:10.1007/BF02288892](https://doi.org/10.1007/BF02288892)

## See also

[`reliability_alpha`](https://yelleknek.github.io/DMAR/reference/reliability_alpha.md),
[`reliability_split_half`](https://yelleknek.github.io/DMAR/reference/reliability_split_half.md)

## Examples

``` r
reliability_lambda6(USArrests, ci_method = "none")
#>  coefficient estimate ci_lower ci_upper N  n_items ci_method
#>  lambda6     0.777    <NA>     <NA>     50 4       none     
reliability_lambda6(S = cov(USArrests), N = nrow(USArrests))
#>  coefficient estimate ci_lower ci_upper N  n_items ci_method
#>  lambda6     0.777    <NA>     <NA>     50 4       none     
```
