# Estimated Marginal Means From a Retained ANCOVA Fit

Estimated Marginal Means From a Retained ANCOVA Fit

## Usage

``` r
dmar_emmeans(object, specs, ...)
```

## Arguments

- object:

  A result from
  [`ancova`](https://yelleknek.github.io/DMAR/reference/ancova.md)
  computed with `retain_fit = TRUE`, or a single-response Gaussian lm or
  single-stratum aov fit.

- specs:

  Specifications for
  [`emmeans::emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html).

- ...:

  Additional arguments for
  [`emmeans::emmeans()`](https://rvlenth.github.io/emmeans/reference/emmeans.html),
  including target-grid weights. These control the requested emmeans
  analysis.

## Value

The object returned by the optional package emmeans.

## Details

The example requires the suggested package emmeans.

## Examples

``` r
fit <- ancova(iris, "Sepal.Length", "Species", "Petal.Width",
  retain_fit = TRUE
)
#> Warning: The observed F_value is below the alpha_lower critical value of the central F-distribution, so the lower confidence limit on partial eta squared is 0.
#> Warning: The observed F_value is below the alpha_lower critical value of the central F-distribution, so the lower confidence limit on partial omega squared is 0.
dmar_emmeans(fit, ~Species)
#>  Species    emmean     SE  df lower.CL upper.CL
#>  setosa       5.88 0.1970 146     5.49     6.27
#>  versicolor   5.82 0.0723 146     5.68     5.96
#>  virginica    5.83 0.1740 146     5.49     6.17
#> 
#> Confidence level used: 0.95 
```
