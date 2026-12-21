# Glance at an MBCO Mediation Fit

Returns a one-row `data.frame` of full-model summaries from a
[`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md)
table, in the column convention used by the broom ecosystem.

## Usage

``` r
# S3 method for class 'dmar_mediation_mbco'
glance(x, ...)
```

## Arguments

- x:

  A `dmar_mediation_mbco` object returned by
  [`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md).

- ...:

  Unused.

## Value

A one-row `data.frame` with columns `nobs`, `npar`, `deviance`, `AIC`,
`BIC`, `logLik`.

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
generics::glance(fit)
#>   nobs npar deviance      AIC      BIC    logLik
#> 1  250    9 2008.899 2026.899 2058.592 -1004.449
```
