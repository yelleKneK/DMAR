# Allocate Multiple R Squared to Individual Predictors

Compute general dominance weights or Johnson's relative weights for an
unweighted linear regression of a continuous outcome with an intercept.

## Usage

``` r
relative_importance(
  data,
  outcome,
  predictors,
  method = c("dominance", "johnson"),
  ci_method = c("none", "percentile"),
  B = 1000L,
  conf_level = 0.95,
  progress = NULL,
  seed = NULL
)
```

## Arguments

- data:

  Data frame of independent cases.

- outcome:

  Name of the numeric outcome column.

- predictors:

  Unique names of numeric predictor columns. All subset calculations use
  the same cases complete on the selected variables.

- method:

  General dominance averages the increase in R squared from adding each
  predictor over all orders of entry. Johnson's method uses the
  symmetric square root of the predictor correlation matrix.

- ci_method:

  Point estimates alone or pointwise case-bootstrap percentile
  intervals.

- B:

  Number of attempted bootstrap resamples.

- conf_level:

  Nominal interval level.

- progress:

  Optional bootstrap callback accepting attempted and total.

- seed:

  Optional seed preserving the caller's random-number stream.

## Value

One row per predictor giving its contribution on the R-squared scale and
interval limits. Attributes include the full R squared, rows used,
method and bootstrap diagnostics.

## Details

Each column receives a nonnegative share of the observed R squared.
Individual weights are not unique causal effects. General dominance
enumerates all subsets, so computation grows exponentially. This
implementation supports up to 16 predictors for general dominance.
Rank-deficient bootstrap samples are counted and excluded jointly.

## References

Budescu, D. V. (1993). Dominance analysis: A new approach to the problem
of relative importance of predictors in multiple regression.
*Psychological Bulletin, 114*(3), 542–551.
[doi:10.1037/0033-2909.114.3.542](https://doi.org/10.1037/0033-2909.114.3.542)

Johnson, J. W. (2000). A heuristic method for estimating the relative
weight of predictor variables in multiple regression. *Multivariate
Behavioral Research, 35*(1), 1–19.
[doi:10.1207/S15327906MBR3501_1](https://doi.org/10.1207/S15327906MBR3501_1)

## Examples

``` r
relative_importance(mtcars, "mpg", c("wt", "hp", "disp"))
#>  predictor estimate ci_lower ci_upper
#>  wt        0.325    <NA>     <NA>    
#>  hp        0.233    <NA>     <NA>    
#>  disp      0.268    <NA>     <NA>    
```
