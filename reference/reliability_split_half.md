# Reliability for a Prespecified Split of a Scale

Estimate the reliability of a total obtained by adding two prespecified
half scores, each of which is a unit-weighted sum of its items.

## Usage

``` r
reliability_split_half(
  data = NULL,
  halves,
  S = NULL,
  N = NULL,
  method = c("guttman", "spearman_brown"),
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

- halves:

  List of two nonempty character vectors naming the items in each half.
  Sets must be disjoint. Only selected items enter the analysis.

- S:

  Alternatively, a sample covariance matrix on the same cases for all
  entries, with the usual divisor N minus one. Supplying a correlation
  matrix estimates reliability for the sum of standardized items.

- N:

  Number of respondents represented by `S`.

- method:

  By default `"guttman"` reports four times the covariance of the two
  half scores divided by the total score variance. `"spearman_brown"`
  requires equal numbers of items in the halves and reports twice their
  correlation divided by one plus that correlation.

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

A fitted table with the coefficient, estimate, limits, sample size and
item count. The `halves` attribute records the exact split. See
[`reliability_lambda6`](https://yelleknek.github.io/DMAR/reference/reliability_lambda6.md)
for resampling diagnostics.

## Details

The Guttman coefficient is the split-specific lower bound under the
classical uncorrelated-error assumptions. The choice of split is fixed
across resamples. Searching observed splits for a maximum changes the
estimand. The Spearman–Brown interpretation requires parallel halves.
Equal item counts alone do not establish parallelism. The two formulas
agree for equal half-score variances. Negative estimates are retained.
Approximate case-bootstrap intervals reflect sampling of respondents for
this fixed split. Summary input must name both matrix dimensions.

## References

Guttman, L. (1945). A basis for analyzing test-retest reliability.
*Psychometrika, 10*, 255–282.
[doi:10.1007/BF02288892](https://doi.org/10.1007/BF02288892)

## Examples

``` r
halves <- list(c("Murder", "Assault"), c("UrbanPop", "Rape"))
reliability_split_half(USArrests, halves, ci_method = "none")
#>  coefficient estimate ci_lower ci_upper N  n_items ci_method
#>  guttman     0.355    <NA>     <NA>     50 4       none     
```
