# Modified Comparative Fit Index Across Measurement Invariance Models

Compare an ordinary multigroup CFA invariance sequence with the
positively keyed, correlated baseline model of Lai and Yoon (2015).

## Usage

``` r
invariance_cfi(data, factors, group)
```

## Arguments

- data:

  Data frame of independent cases with numeric continuous items.

- factors:

  Named list of disjoint indicator names, one or more factors with at
  least three indicators each. Key the indicators so loadings within
  each factor point in the same direction.

- group:

  Name of the grouping column. At least two observed groups are
  required. The models share all cases complete on the group and
  indicators.

## Value

A table with one row per invariance model, its chi-square, df,
conventional CFI and its change, and stepwise modified indices under the
previous and current references. The `group_chisq` attribute gives the
groups' contributions to each model's total normal-ML chi-square. The
baseline attribute records its chi-square, df, rho, phi, fitted means
and covariance. Group sizes and the original row numbers are retained.

## Details

The baseline holds means and variances equal across groups. All
within-factor indicator correlations equal rho, and all between-factor
indicator correlations equal rho times the common factor correlation
phi. There are 2p + 2 parameters for p indicators and multiple factors,
or 2p + 1 for one factor. The configural, metric, scalar and strict
models use ordinary normal ML. Write e = chi-square minus df, d =
e(current) minus e(previous), and b = e(baseline). Page 242 prints
different denominator references for Studies 1 and 2. Both stepwise
indices equal one minus max(d, 0) divided by max(b minus the reference
e, d, 0). The previous-model reference reproduces the printed metric
equation. The current-model reference reproduces the printed scalar
equation. The authors do not print a separate strict equation. Both
conventions are identified at each transition. The configural model has
no preceding model. A zero denominator gives an unavailable result. A
fitted baseline on the boundary does not supply a regular chi-square
reference. Changes in CFI are descriptive comparisons, and this function
sets no decision cutoff.

## References

Lai, M. H. C., & Yoon, M. (2015). A modified comparative fit index for
factorial invariance studies. *Structural Equation Modeling*, 22(2),
236–248.
[doi:10.1080/10705511.2014.935928](https://doi.org/10.1080/10705511.2014.935928)

## Examples

``` r
d <- lavaan::HolzingerSwineford1939
invariance_cfi(d, list(visual = paste0("x", 1:3), text = paste0("x", 4:6)),
  group = "school"
)
#>  model      chisq  df cfi   cfi_change modified_cfi_previous
#>  configural 28.565 16 0.980 <NA>       <NA>                 
#>  metric     38.947 20 0.970 -0.010     0.955                
#>  scalar     63.978 24 0.938 -0.033     0.844                
#>  strict     76.007 30 0.928 -0.009     0.947                
#>  modified_cfi_current
#>  <NA>                
#>  0.953               
#>  0.815               
#>  0.944               
```
