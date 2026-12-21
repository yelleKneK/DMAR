# Score Named Scales With Explicit Item Keys

Form respondent-level scores from prespecified signed weights. A
negative weight reflects the item about its stated response bounds
before weighting.

## Usage

``` r
score_scales(
  data,
  keys,
  bounds = NULL,
  min_items = NULL,
  statistic = c("mean", "sum")
)
```

## Arguments

- data:

  A data frame of numeric item responses.

- keys:

  Named list, one numeric vector per scale. Name each nonzero signed
  weight with its item column. An item may belong to several scales.

- bounds:

  Optional two-column matrix of lower and upper response bounds, with
  item names as row names. Required for reversed items.

- min_items:

  Minimum observed items per scale. The default requires every item.
  Supply one integer for all scales or a named integer vector.

- statistic:

  Use `"mean"` for the weighted mean of observed items. Use `"sum"` for
  a complete weighted sum. The sum requires every item to preserve its
  scale.

## Value

A table with input row position, scale, observed and total item counts,
and score. An insufficiently complete response has a missing score. Rows
are retained in input order within each scale.

## Examples

``` r
x <- data.frame(a = c(1, 3), b = c(5, 1))
score_scales(x, list(trust = c(a = 1, b = -1)),
  bounds = rbind(b = c(1, 5))
)
#>   row scale n_items n_observed score
#> 1   1 trust       2          2     1
#> 2   2 trust       2          2     4
```
