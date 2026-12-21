# Canonical Correlations and Multivariate Set Association

Estimate correlations between successively chosen standardized linear
combinations of two variable sets. Cohen's set R-squared summarizes how
much of the generalized variance of one set the other explains.

## Usage

``` r
canonical_correlation(
  data = NULL,
  x,
  y,
  covariates = NULL,
  adjust = c("both", "x", "y"),
  S = NULL,
  N = NULL
)

set_correlation(
  data = NULL,
  x,
  y,
  covariates = NULL,
  adjust = c("both", "x", "y"),
  S = NULL,
  N = NULL
)
```

## Arguments

- data:

  Numeric matrix or data frame with one independent observation per row.
  All calculations use the same rows complete on the variables in either
  set and any covariates. Other columns are ignored.

- x, y:

  Nonempty character vectors naming the two disjoint variable sets.

- covariates:

  Optional names of variables to remove by linear regression.

- adjust:

  Remove covariates from `"both"` sets for a partial association
  (default), or from only `"x"` or `"y"` for a semipartial association.
  One-sided adjustment requires covariates.

- S:

  Alternatively a named sample covariance or correlation matrix computed
  on one common sample. Covariances use divisor N minus one.

- N:

  Sample size represented by S. It must exceed the number of selected
  variables including covariates.

## Value

`canonical_correlation()` returns one row per canonical dimension with
its correlation, squared correlation, directional redundancies,
remaining Wilks lambda and approximate test. Its `weights` and
`loadings` attributes give one matrix per set. `set_correlation()`
returns the overall set R-squared, Wilks lambda, directional total
redundancies, overall test and N. Both retain selected variables,
adjustment and original complete row indices.

## Details

The first canonical correlation is the largest correlation of a linear
combination of x with a linear combination of y. Later pairs maximize
the correlation subject to orthogonality to preceding scores within each
set. Weights apply to the standardized variables after any requested
adjustment. For each pair, its largest absolute x loading is oriented
positively. Tied roots identify a subspace whose individual directions
are arbitrary. Each directional redundancy is the mean squared structure
loading in the receiving set times the squared canonical correlation.
Summing over roots gives the mean variance in that set explained by the
other set.

Cohen's set R-squared is one minus the product over roots of one minus
the squared correlation. It reduces to ordinary multiple R-squared when
one set contains a single variable. It differs from the average fraction
of marginal variance explained. Sample correlations are selected for
maximal association and can be optimistic with small N.

Each approximate Bartlett chi-square test concerns its root and all
smaller population roots jointly. The test assumes independent
multivariate-normal cases and an interior, nonsingular population
covariance. Common covariates reduce the residual degrees of freedom.
One-sided adjustment receives descriptive estimates only. At a
numerically perfect root the reference distribution is unavailable. The
fitted table gives tests of the remaining roots together.

## References

Hotelling, H. (1936). Relations between two sets of variates.
*Biometrika, 28*, 321–377.
[doi:10.1093/biomet/28.3-4.321](https://doi.org/10.1093/biomet/28.3-4.321)

Bartlett, M. S. (1941). The statistical significance of canonical
correlations. *Biometrika, 32*, 29–37.
[doi:10.1093/biomet/32.1.29](https://doi.org/10.1093/biomet/32.1.29)

Cohen, J. (1982). Set correlation as a general multivariate
data-analytic method. *Multivariate Behavioral Research, 17*, 301–341.
[doi:10.1207/s15327906mbr1703_2](https://doi.org/10.1207/s15327906mbr1703_2)

## Examples

``` r
canonical_correlation(mtcars, c("mpg", "disp"), c("wt", "hp"))
#>  root correlation squared_correlation redundancy_x_given_y redundancy_y_given_x
#>  1    0.957       0.916               0.845                0.750               
#>  2    0.008       0.000               0.000                0.000               
#>  wilks_lambda chi_square df p_value  test_status N 
#>  0.084        70.614     4  < 0.0001 approximate 32
#>  1.000        0.002      1  0.9672   approximate 32
set_correlation(mtcars, c("mpg", "disp"), c("wt", "hp"), covariates = "am")
#>  set_R2 wilks_lambda redundancy_x_given_y redundancy_y_given_x chi_square df
#>  0.880  0.120        0.775                0.748                58.376     4 
#>  p_value  test_status N 
#>  < 0.0001 approximate 32
```
