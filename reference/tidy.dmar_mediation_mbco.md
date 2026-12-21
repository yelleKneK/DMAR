# Tidy an MBCO Mediation Table

Returns the effect rows of a
[`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md)
table in the column convention used by the broom ecosystem. The
`statistic` column is the MBCO likelihood ratio statistic.

## Usage

``` r
# S3 method for class 'dmar_mediation_mbco'
tidy(x, ...)
```

## Arguments

- x:

  A `dmar_mediation_mbco` object returned by
  [`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md).

- ...:

  Unused.

## Value

A `data.frame` with columns `term`, `estimate`, `se`, `statistic`,
`p_value`, `ci_lower`, `ci_upper`, and `conf_level`, the level of the
intervals.

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# Illustrate extraction with the correlation matrix of three variables.
S <- matrix(c(1, 0.4, 0.25, 0.4, 1, 0.5, 0.25, 0.5, 1), 3, 3)
vars <- c("x", "m", "y")
dimnames(S) <- list(vars, vars)
model <- "m ~ a*x
          y ~ b*m + c*x"
fit <- mediation_mbco(model,
  S = S, M = c(x = 0, m = 0, y = 0),
  N = 250, x = "x", y = "y", ci_method = "wald"
)
generics::tidy(fit)
#>             term   estimate         se  statistic      p_value    ci_lower
#> 1   total_effect 0.25000000 0.06123720 16.1346303 5.899537e-05  0.12997729
#> 2  direct_effect 0.05952381 0.05964277  0.9940371 3.187577e-01 -0.05737387
#> 3 indirect_via_m 0.19047619 0.03648375 43.5883468 4.052450e-11  0.11896936
#>    ci_upper conf_level
#> 1 0.3700227       0.95
#> 2 0.1764215       0.95
#> 3 0.2619830       0.95
```
