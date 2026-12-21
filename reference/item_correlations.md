# Correlations Among Continuous and Ordered Items

Continuous pairs use Pearson correlations, ordered pairs use polychoric
correlations (tetrachoric for two binary items), and mixed pairs use
polyserial correlations. Ordered categories represent intervals of an
underlying normal response. The joint distribution of each
latent-response pair is assumed bivariate normal. Estimates use
[`lavCor`](https://rdrr.io/pkg/lavaan/man/lavCor.html) and its two-step
thresholds.

## Usage

``` r
item_correlations(
  data,
  items = NULL,
  ordered = NULL,
  missing = c("listwise", "pairwise")
)
```

## Arguments

- data:

  A named data frame or matrix of item responses.

- items:

  Names of items to analyze. The default uses all columns.

- ordered:

  Names of ordered items, or `TRUE` for all items. Ordered factors are
  recognized automatically. Numeric category codes are ranked by their
  numeric values.

- missing:

  Use `"listwise"` for one complete-case sample or `"pairwise"` for
  available pairs and univariate thresholds.

## Value

A [`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
with one row per unique pair, its correlation, method and joint
observation count. The `correlation` attribute holds the named matrix.
The `thresholds` table records each standardized threshold, the
categories on either side and the number of observed responses.
`sample_basis` records the missing-data method, input and used row
counts, ordered items and positive-definiteness. A pairwise matrix can
be indefinite. The estimates are returned without smoothing.

## Examples

``` r
data <- data.frame(score = 1:10, response = ordered(rep(1:2, 5)))
item_correlations(data)
#>  item_1 item_2   correlation method     n 
#>  score  response 0.218       polyserial 10
```
