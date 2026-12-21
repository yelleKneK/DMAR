# Stratified Alpha for a Sum of Distinct Subscales

Estimate the reliability of the unit-weighted sum of all selected items.
Each subscale supplies its own coefficient alpha and observed score
variance.

## Usage

``` r
reliability_alpha_stratified(
  data,
  subscales,
  B = 1000L,
  conf_level = 0.95,
  ci_method = c("percentile", "bca"),
  progress = NULL,
  seed = NULL
)
```

## Arguments

- data:

  Data frame of independent respondents with numeric item scores.

- subscales:

  Named list of disjoint item sets. Each subscale must have at least two
  items. Supply scores already keyed in the intended direction.

- B:

  Number of attempted case-bootstrap resamples.

- conf_level:

  Nominal confidence level.

- ci_method:

  Percentile or bias-corrected and accelerated case bootstrap.

- progress:

  Optional callback accepting attempted and total resamples.

- seed:

  Optional seed preserving the caller's random-number stream.

## Value

A table giving the estimate, percentile or BCa interval and sample size.
The subscales attribute reports each score variance, alpha and
contribution to error variance. Bootstrap diagnostics accompany the
result.

## Details

On one common complete-case sample, the estimate is one minus the sum of
the subscale error variances divided by the variance of the total score.
A subscale's estimated error variance is its observed score variance
times one minus its alpha. The population interpretation assumes
uncorrelated errors across subscales. Resampling participants preserves
the associations between their subscale scores.

## References

Cronbach, L. J., Schönemann, P., & McKie, D. (1965). Alpha coefficients
for stratified-parallel tests. *Educational and Psychological
Measurement, 25*(2), 291–312.
[doi:10.1177/001316446502500201](https://doi.org/10.1177/001316446502500201)

## Examples

``` r
sets <- list(first = paste0("x", 1:3), second = paste0("x", 4:6))
reliability_alpha_stratified(lavaan::HolzingerSwineford1939, sets,
  B = 400L,
  seed = 4
)
#>  term     value
#>  estimate 0.831
#>  ci_lower 0.794
#>  ci_upper 0.859
#>  N        301  
#> 
#> Confidence level: 95%
#> 
#> Bootstrap: 400 replications attempted, 400 returned a value
```
