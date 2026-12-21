# Compare Factor Correlations Under Three Measurement Procedures

Estimates each pairwise factor correlation under joint ML, local
structural-after-measurement (SAM), and Spearman's correction for
attenuation of equal-weight sums using standalone model-implied omegas.
The example requires the suggested package lavaan.

## Usage

``` r
fa_compare_correlations(data, factors)
```

## Arguments

- data:

  Data frame of independent cases with continuous numeric items. Other
  columns have no bearing on the sample.

- factors:

  Named list of at least two disjoint sets of at least three item names.
  Factor and item names must be distinct, syntactic R names. The first
  item in each set fixes its factor's positive orientation.

## Value

A table of pairs with `joint_ml`, `local_sam`, `spearman_omega`,
`sum_correlation`, the two standalone reliabilities and the
complete-case sample size. The `rows_used` attribute identifies the
original records. The `sum_orientation` attribute identifies the sign of
each sum relative to the marker.

## Details

All three procedures use the same complete cases. Joint ML fits the
correlated factor model. Local SAM uses separate measurement blocks and
a saturated structural covariance model. The correction for attenuation
divides the correlation of the two sums by the square root of the
product of their model-implied reliabilities. Sum scores use the
supplied item coding and original units. Apply intended reverse scoring
before fitting. For comparison, all three estimates are oriented toward
the first item of each factor. The signed association between that
factor and its supplied sum determines the sign used for the correction.

With a correctly specified congeneric model and uncorrelated errors,
these procedures target the same population factor correlation. Model
misspecification and sampling error can produce different values. A
correction exceeding one in absolute value is retained. If a sum has
zero model-implied common variance, its correction is undefined.

## See also

[`fa_compare_loadings`](https://yelleknek.github.io/DMAR/reference/fa_compare_loadings.md),
[`sem_sam_correlations`](https://yelleknek.github.io/DMAR/reference/sem_sam_correlations.md),
[`reliability_omega`](https://yelleknek.github.io/DMAR/reference/reliability_omega.md)

## Examples

``` r
blocks <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6),
               speed = paste0("x", 7:9))
fa_compare_correlations(lavaan::HolzingerSwineford1939, blocks)
#>  lhs     rhs     joint_ml local_sam spearman_omega sum_correlation omega_lhs
#>  visual  textual 0.459    0.388     0.419          0.314           0.633    
#>  visual  speed   0.471    0.393     0.409          0.271           0.633    
#>  textual speed   0.283    0.248     0.286          0.225           0.886    
#>  omega_rhs N  
#>  0.886     301
#>  0.696     301
#>  0.696     301
```
