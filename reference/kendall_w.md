# Kendall's Coefficient of Concordance

Measures how closely a fixed panel of raters ranks the same targets. The
coefficient uses within-rater midranks and accounts for ties.

## Usage

``` r
kendall_w(
  ratings,
  test_method = c("chi_square", "permutation"),
  ci_method = c("none", "percentile"),
  conf_level = 0.95,
  R = 10000L,
  B = 1000L,
  seed = NULL
)
```

## Arguments

- ratings:

  A matrix or data frame with one target per row and one rater per
  column. Supply numeric scores or ordered-factor columns, with higher
  values pointing in a common direction. Rows with any missing rating
  are omitted for all raters. At least two complete targets and two
  raters are required.

- test_method:

  The default `"chi_square"` uses the approximate Friedman test. Set
  `"permutation"` to independently shuffle the target labels within
  raters. The permutation test conditions on each rater's scores and
  tests independent, exchangeable rankings.

- ci_method:

  The default `"none"` returns the coefficient and test. Select
  `"percentile"` for a pointwise confidence interval under independent
  sampling of targets with these raters fixed.

- conf_level:

  Confidence level. The default is 0.95.

- R:

  Number of Monte Carlo permutations; default 10000.

- B:

  Number of bootstrap samples for the percentile interval. The default
  is 1000. See
  [`dmar_bootstrap`](https://yelleknek.github.io/DMAR/reference/dmar_bootstrap.md)
  for count rules.

- seed:

  Optional integer seed for resampling. A supplied seed restores the
  caller's random-number state on return. Each resampling calculation
  starts at the supplied seed.

## Value

A `dmar_tbl` giving `kendall_w`, the Friedman statistic `chi_square`,
`df`, `p_value`, the input and complete target counts, rater count,
interval limits, and the permutation and usable bootstrap counts when
requested. The `test_method` and `ci_method` attributes record the
choices.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

Within each rater's column, replace ties by their average rank and
center ranks at \\(n+1)/2\\. For centered ranks \\r\_{ij}\\ on \\n\\
targets and \\m\\ raters, \$\$W = \frac{\sum_i (\sum_j r\_{ij})^2} {m
\sum_i \sum_j r\_{ij}^2}.\$\$ The denominator uses the dispersion of the
actual midranks and thus includes the usual tie correction. Concordance
is undefined when every rater gives every target an identical score
within that rater. A rater with some ties, including a constant rater in
a mixed panel, is retained. The test statistic is \\m(n-1)W\\ with
\\n-1\\ degrees of freedom for the chi-square approximation. That
approximation can be conservative with few raters (Legendre, 2005). The
permutation p-value includes the observed ranking in its numerator and
denominator.

The bootstrap samples whole rows with replacement and reranks each
rater's scores in each sample. Its interval concerns the population of
targets represented by those rows. Resamples with no within-rater
variation are counted and dropped. The recorded bootstrap status
indicates whether enough usable resamples remained for an interval.

## References

Kendall, M. G., & Babington Smith, B. (1939). The problem of m rankings.
*The Annals of Mathematical Statistics, 10*, 275–287.
[doi:10.1214/aoms/1177732186](https://doi.org/10.1214/aoms/1177732186)

Legendre, P. (2005). Species associations: The Kendall coefficient of
concordance revisited. *Journal of Agricultural, Biological, and
Environmental Statistics, 10*, 226–245.
[doi:10.1198/108571105X46642](https://doi.org/10.1198/108571105X46642)

## See also

[`friedman.test`](https://rdrr.io/r/stats/friedman.test.html),
[`krippendorff_alpha`](https://yelleknek.github.io/DMAR/reference/krippendorff_alpha.md)

## Examples

``` r
ratings <- cbind(c(1, 1, 3, 4, 5), c(1, 2, 2, 5, 4), 1:5)
kendall_w(ratings)
#>  term       value  ci_method
#>  kendall_w  0.925  none     
#>  chi_square 11.103 none     
#>  df         4      none     
#>  p_value    0.0254 none     
#>  n_input    5      none     
#>  n_targets  5      none     
#>  n_raters   3      none     
#>  ci_lower   <NA>   none     
#>  ci_upper   <NA>   none     
#>  R          <NA>   none     
#>  B_used     <NA>   none     
kendall_w(ratings, test_method = "permutation", R = 499, seed = 17)
#>  term       value  ci_method
#>  kendall_w  0.925  none     
#>  chi_square 11.103 none     
#>  df         4      none     
#>  p_value    0.0020 none     
#>  n_input    5      none     
#>  n_targets  5      none     
#>  n_raters   3      none     
#>  ci_lower   <NA>   none     
#>  ci_upper   <NA>   none     
#>  R          499    none     
#>  B_used     <NA>   none     
```
