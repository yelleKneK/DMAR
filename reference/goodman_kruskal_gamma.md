# Goodman–Kruskal Gamma and Directional Somers' D

Measure concordance of two ordered categorical variables.

## Usage

``` r
goodman_kruskal_gamma(counts, conf_level = 0.95)

somers_d(counts, conf_level = 0.95)
```

## Arguments

- counts:

  A matrix of nonnegative counts, ordered from low to high along both
  dimensions. Rows are the predictor and columns the outcome for
  Somers' D. Transpose the table to reverse that direction.

- conf_level:

  Nominal confidence level.

## Value

A fitted table with interval limits, the coefficient, its delta-method
standard error, and total sample size. Its `ci_method` attribute records
the interval construction.

## Details

A concordant pair is ordered the same way on both variables. Gamma
divides the excess of concordant over discordant pairs by the number of
pairs untied on both variables. Somers' D instead divides by the number
of pairs untied on the row variable. Intervals use the multinomial delta
method for the ratio and a hyperbolic arctangent transformation. When
the sample has a degenerate first-order standard error or a boundary
estimate, a conservative interval propagates simultaneous
Bonferroni-adjusted exact binomial cell limits through the pair
probabilities. Sparse tables may also require larger samples for
accurate limits.

## References

Goodman, L. A., & Kruskal, W. H. (1954). Measures of association for
cross classifications. *Journal of the American Statistical Association,
49*, 732–764.

Somers, R. H. (1962). A new asymmetric measure of association for
ordinal variables. *American Sociological Review, 27*, 799–811.

## Examples

``` r
ratings <- rbind(c(8, 4, 2), c(2, 5, 3), c(1, 3, 7))
goodman_kruskal_gamma(ratings)
#>  term     value ci_method        
#>  ci_lower 0.246 multinomial_delta
#>  gamma    0.648 multinomial_delta
#>  ci_upper 0.860 multinomial_delta
#>  se       0.154 multinomial_delta
#>  N        35    multinomial_delta
#> 
#> Confidence level: 95%
somers_d(ratings)
#>  term     value ci_method        
#>  ci_lower 0.176 multinomial_delta
#>  somers_d 0.465 multinomial_delta
#>  ci_upper 0.680 multinomial_delta
#>  se       0.130 multinomial_delta
#>  N        35    multinomial_delta
#> 
#> Confidence level: 95%
```
