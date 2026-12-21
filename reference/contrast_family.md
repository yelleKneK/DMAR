# Linear Contrasts and Their Joint Test in a Fitted Linear Model

Test a family of linear combinations of fitted cell or marginal means,
or of the model coefficients. Row tests use Student's t distribution. An
optional joint F test uses the covariance among the contrasts. Both use
the fitted model's residual degrees of freedom.

## Usage

``` r
contrast_family(
  model,
  contrasts,
  null = 0,
  basis = c("means", "coefficients"),
  by = NULL,
  weights = c("equal", "proportional"),
  target_proportions = NULL,
  conf_level = 0.95,
  adjust = c("none", "holm", "bonferroni"),
  joint = TRUE
)
```

## Arguments

- model:

  A single-response, single-stratum Gaussian lm or aov fit.

- contrasts:

  Numeric matrix with one contrast per row. With `basis = "means"`,
  columns follow the rows of
  [`adjusted_means`](https://yelleknek.github.io/DMAR/reference/adjusted_means.md)
  at the specified grid. With `basis = "coefficients"` the columns
  follow `coef(model)`. Named columns are reordered to match the grid
  labels (for example `"group = A"`) or the coefficient names. A vector
  gives one row.

- null:

  Hypothesized value, either one value for all rows or one value per row
  in row order. The default tests zero.

- basis:

  Whether contrasts weight the means or the coefficients.

- by:

  `NULL` (default) for the cell means table, or a character vector
  naming one or more of the model's factors for their marginal means.
  The output rows cross the named factors in the order given, first
  factor varying fastest.

- weights:

  Weighting used to average cell predictions into marginal means, so it
  matters only when `by` is supplied and the data are unbalanced.
  `"equal"` (default) weights every combination of the averaged-over
  factors equally; `"proportional"` weights each combination by its
  observed frequency.

- target_proportions:

  Optional data frame giving one row for each combination of the factors
  averaged over, named factor columns, and a numeric `proportion` column
  summing to one. The same target distribution applies for every
  combination in `by`. Supply this table alone or choose the existing
  equal or proportional weights.

- conf_level:

  Nominal confidence level for the intervals (default `0.95`). A numeric
  level must be greater than 0 and less than 1.

- adjust:

  P-value adjustment across the row tests. Bonferroni also supplies
  simultaneous intervals. Holm supplies adjusted p-values and marginal
  intervals. The joint F test is a single hypothesis.

- joint:

  Include the joint test of all specified restrictions.

## Value

A fitted table with one row per contrast and an optional joint row.
Attributes `contrast_covariance` and `linear_functions` carry the
covariance and coefficient weights in the reported order.

## Details

The fitted model determines the covariance of the coefficient estimates.
The contrast covariance is \\L V L'\\ and an estimable joint test uses
its rank for the numerator degrees of freedom. Redundant restrictions
are permitted when their nulls agree. Nonestimable contrasts have
missing inference and an explicit status. A joint hypothesis containing
such a contrast has no reported test.

## Examples

``` r
fit <- lm(breaks ~ wool*tension, data = warpbreaks)
contrast_family(fit, rbind(L_vs_M = c(1, -1, 0), M_vs_H = c(0, 1, -1)),
  by = "tension", adjust = "holm"
)
#>  hypothesis test estimate null se    ci_lower ci_upper statistic df_1 df_2
#>  L_vs_M     t    10.000   0    3.647 2.668    17.332   2.742     1    48  
#>  M_vs_H     t    4.722    0    3.647 -2.610   12.055   1.295     1    48  
#>  joint      F    <NA>     <NA> <NA>  <NA>     <NA>     8.498     2    48  
#>  p_value p_adjusted status   
#>  0.0086  0.0171     estimable
#>  0.2015  0.2015     estimable
#>  0.0007  0.0007     estimable
#> 
#> Confidence level: 95%
```
