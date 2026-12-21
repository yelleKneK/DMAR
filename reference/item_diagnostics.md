# Item-Total Correlations and Reliability After Item Deletion

Computes Pearson correlations between each item and the equally weighted
sum of the scored items, and with the sum of the remaining items. Alpha
uses the raw covariance matrix of the remaining items. Optional omega
refits the one-factor model after each deletion using
[`reliability_omega`](https://yelleknek.github.io/DMAR/reference/reliability_omega.md)
and its observed-score denominator. The complete-case sample for the
original item set is used throughout so differences across deletions
refer to the same respondents.

## Usage

``` r
item_diagnostics(data, items = NULL, omega = FALSE, pattern = NULL)
```

## Arguments

- data:

  A named data frame or matrix of numeric item scores. Reverse-score
  items as intended before calling this function.

- items:

  Names of at least three scored items. Defaults to all.

- omega:

  Logical. Compute omega after each deletion. At least three retained
  items are required to fit its one-factor model.

- pattern:

  Optional finite numeric matrix of factor pattern loadings. Rows must
  name each analyzed item once and columns represent factors.

## Value

A [`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
with one row per item, the item-total and corrected item-total
correlations, alpha if dropped, and, when requested, omega if dropped
and a diagnostic for a non-estimable refit. When `pattern` is supplied,
`complexity` is the squared sum of squared loadings divided by the sum
of fourth powers for each item. A row of zero loadings gives `NA`. An
undefined correlation or coefficient is `NA`. The `sample_basis`
attribute records the complete sample and total row counts.

## Examples

``` r
item_diagnostics(iris[1:4])
#>  item         item_total corrected_item_total alpha_if_dropped
#>  Sepal.Length 0.941      0.894                0.454           
#>  Sepal.Width  -0.223     -0.349               0.877           
#>  Petal.Length 0.971      0.863                0.489           
#>  Petal.Width  0.954      0.921                0.467           
```
