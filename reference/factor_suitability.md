# KMO Measures and Bartlett's Test of an Identity Correlation Matrix

Compare squared correlations with squared partial correlations
controlling all other items, both overall and by item (Kaiser and Rice,
1974). Bartlett's approximate chi-square test of an identity population
correlation matrix assumes independent multivariate normal observations
and a common Pearson sample. Neither diagnostic determines the number of
factors or establishes that a proposed factor model fits.

## Usage

``` r
factor_suitability(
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
with an overall KMO, one item measure of sampling adequacy per item and
Bartlett's statistic, degrees of freedom and p-value. Bartlett's row
identifies the reason when the ordered or pairwise data basis does not
support its reference distribution. A KMO with zero denominator is
undefined. The `correlations` attribute contains the pairwise methods,
sample sizes, matrix and thresholds from
[`item_correlations`](https://yelleknek.github.io/DMAR/reference/item_correlations.md).

## References

Kaiser, H. F., and Rice, J. (1974). Little Jiffy, Mark IV. Educational
and Psychological Measurement, 34, 111-117.
[doi:10.1177/001316447403400115](https://doi.org/10.1177/001316447403400115)
. Bartlett, M. S. (1950). Tests of significance in factor analysis.
British Journal of Statistical Psychology, 3, 77-85.

## Examples

``` r
factor_suitability(iris[1:4])
#>  term     item         estimate df   p_value  diagnostic
#>  kmo      <NA>         0.540    <NA> <NA>     <NA>      
#>  item_msa Sepal.Length 0.584    <NA> <NA>     <NA>      
#>  item_msa Sepal.Width  0.270    <NA> <NA>     <NA>      
#>  item_msa Petal.Length 0.531    <NA> <NA>     <NA>      
#>  item_msa Petal.Width  0.634    <NA> <NA>     <NA>      
#>  bartlett <NA>         706.959  6    < 0.0001 <NA>      
```
