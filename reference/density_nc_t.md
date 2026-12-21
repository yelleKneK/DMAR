# Density of the Noncentral t Distribution

Evaluate the noncentral t density for plotting or numerical analysis.
For large noncentralities this function integrates the conditional
normal density over the independent chi-square denominator. It uses the
same density evaluator as the noncentral t interval calculations.

## Usage

``` r
density_nc_t(x, df, ncp = 0)
```

## Arguments

- x:

  Numeric vector of evaluation points. Infinite points have zero
  density. Missing points have missing density.

- df:

  A positive number of degrees of freedom. Positive infinity gives the
  limiting normal distribution with unit variance.

- ncp:

  Finite noncentrality, either one value or one per point.

## Value

A numeric vector of densities at the supplied points.

## See also

[`ci_nc_t`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md),
[`stats::dt`](https://rdrr.io/r/stats/TDist.html)

## Examples

``` r
density_nc_t(c(39, 40, 41), df = 40, ncp = 40)
#> [1] 0.08668270 0.08669349 0.08271509
```
