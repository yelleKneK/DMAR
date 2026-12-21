# First Order Inference for a Function of Model Coefficients

Estimate a scalar differentiable function of named coefficients, its
delta-method standard error and a normal-theory confidence interval.

## Usage

``` r
delta_method(model, g, cov_matrix = NULL, gradient = NULL, conf_level = 0.95)
```

## Arguments

- model:

  A fitted object whose [`coef()`](https://rdrr.io/r/stats/coef.html)
  method returns a finite named vector and whose
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) method supplies the
  corresponding sampling covariance. Alternatively supply a named
  coefficient vector.

- g:

  A function of that named vector returning one finite real value.

- cov_matrix:

  Optional sampling covariance matrix of the estimated coefficients.
  Required for vector input. Both dimensions must have the coefficient
  names. They are reordered to match the fitted coefficients. A
  design-appropriate robust covariance can be supplied here.

- gradient:

  Optional function returning the named first derivatives at its
  argument, or a named gradient evaluated at the coefficients. Without
  it, the function uses central differences with a numerical smoothness
  check. Supply an analytical derivative when numerical perturbations
  approach the boundary of the domain.

- conf_level:

  Nominal confidence level. Default 0.95.

## Value

A one-row fitted table with the estimate, standard error and interval
limits. Its `gradient` attribute records the derivatives in coefficient
order.

## Details

If the coefficient covariance is V and the derivative vector is d, the
estimated variance is d' V d. The approximate interval applies a normal
critical value on the scale returned by g. The target must be
differentiable near the population parameter and have positive
first-order sampling variance. A zero estimated variance produces a
warning and unavailable limits. At a stationary point a higher-order
analysis may be needed. A ratio with a denominator near zero can have
poor coverage even when the computed gradient is finite. Limits are
unbounded and can extend outside the parameter space.

## References

Oehlert, G. W. (1992). A note on the delta method. *The American
Statistician, 46*, 27–29.
[doi:10.1080/00031305.1992.10475842](https://doi.org/10.1080/00031305.1992.10475842)

## Examples

``` r
fit <- lm(mpg ~ wt + hp, data = mtcars)
delta_method(fit, function(b) b[["wt"]]/b[["hp"]])
#>  estimate se     ci_lower ci_upper
#>  122.048  50.097 23.860   220.236 
#> 
#> Confidence level: 95%
```
