# Level-Specific Fit of Two-Level Covariance Models

Fits the within- and between-cluster models separately by saturating the
opposite level. At each level a second fit saturates the opposite level
and imposes independence at the level of interest, providing that
level's reference for CFI (Ryu & West, 2009). The example requires the
suggested package lavaan.

## Usage

``` r
sem_fit_multilevel(within_model, between_model, data, cluster)
```

## Arguments

- within_model, between_model:

  One lavaan covariance-model string per level without a level header.
  Both must use the same continuous observed variables. Means are
  unrestricted at the between level. Constraints coupling the two levels
  cannot survive separate saturation.

- data:

  A data frame of complete observations on the model variables.

- cluster:

  The name of a column in `data` identifying clusters.

## Value

A table containing `level`, `N`, `clusters`, `multiplier`, `chisq`,
`df`, `p_value`, `baseline_chisq`, `baseline_df`, `rmsea`, `cfi` and
level-specific `srmr`. An attribute `covariance_residuals` gives the
observed minus implied covariance matrix on each level. The `fits`
attribute holds the four fitted models. With zero target df the test and
RMSEA are undefined.

## Details

For \\N\\ records in \\J\\ independent clusters, RMSEA divides excess
chi-square per degree of freedom by \\N-J\\ within clusters and by \\J\\
between clusters. CFI uses the partially saturated independence model
specific to each level. The estimates assume an ordinary continuous,
normal-theory two-level likelihood. Small cluster counts can produce
imprecise between-level statistics or an inadmissible between-level
covariance.

## References

Ryu, E., & West, S. G. (2009). Level-specific evaluation of model fit in
multilevel structural equation modeling. *Structural Equation Modeling,
16*, 583–601.
[doi:10.1080/10705510903203466](https://doi.org/10.1080/10705510903203466)

## Examples

``` r
m1 <- "fw =~ y1 + y2 + y3"
m2 <- "fb =~ y1 + y2 + y3"
sem_fit_multilevel(m1, m2, lavaan::Demo.twolevel, "cluster")
#>  level   N    clusters multiplier chisq df p_value baseline_chisq baseline_df
#>  within  2500 200      2300       0.000 0  <NA>    1041.687       3          
#>  between 2500 200      200        0.000 0  <NA>    268.997        3          
#>  rmsea cfi   srmr 
#>  <NA>  1.000 0.000
#>  <NA>  1.000 0.000
```
