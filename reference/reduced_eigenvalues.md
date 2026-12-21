# Eigenvalues After a Common-Factor Reduction

Replace the diagonal of the observed correlation matrix with the
communalities estimated by an unrotated maximum likelihood common-
factor model using [`factanal`](https://rdrr.io/r/stats/factanal.html).
By default this is the one-factor reduction used by
[`parallel_analysis`](https://yelleknek.github.io/DMAR/reference/parallel_analysis.md).
Specifying k factors instead uses the k-factor communalities for all
eigenvalues. Negative reduced eigenvalues are retained.

## Usage

``` r
reduced_eigenvalues(S, N, nfactors = 1L)
```

## Arguments

- S:

  Named sample covariance or correlation matrix.

- N:

  Sample size for the fitted reduction.

- nfactors:

  Identified number of factors used to estimate communalities.

## Value

A [`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
of ordered eigenvalues by rank, with attributes `communalities`,
`boundary` (items at the lower uniqueness bound), and `method` giving N
and nfactors.

## Examples

``` r
reduced_eigenvalues(stats::cov(iris[1:4]), nrow(iris))
#>  rank eigenvalue
#>  1    2.785     
#>  2    0.236     
#>  3    0.005     
#>  4    -0.163    
```
