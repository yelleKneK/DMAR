# RMSEA Confidence Intervals for Continuous Mean and Covariance Models

Estimate population RMSEA and its interval for a fitted growth model
using Lai's (2020) bias correction and a Wald interval on the
discrepancy scale. The covariance of sample means and covariances is
estimated empirically. The nonzero eigenvalues may differ.

## Usage

``` r
sem_fit_growth_ci(fit, conf_level = 0.9, method = c("W3", "W2", "W1"))
```

## Arguments

- fit:

  A converged single-group continuous lavaan ML fit with a mean
  structure, the normal likelihood (N scaling), independent complete
  observations, and joint modeling of all observed variables. A robust
  ML test or standard error may have been requested. Linear equality
  constraints are supported. The optimum must be regular and interior.

- conf_level:

  Nominal two-sided confidence level, default .90.

- method:

  The W3 interval uses the average of the first- and second-order
  variance estimates (Equation 47). W2 uses the full second-order
  correction (Equation 39). W1 uses the first-order variance only
  (Equation 38). Lai recommends W2 or W3.

## Value

A fitted table with the lower limit, bias-corrected RMSEA, and upper
limit. The `discrepancy` attribute gives the observed and signed
corrected discrepancy, the estimated bias, its analysis standard error,
both underlying variances, model df and sample size.

## Details

The point estimate uses the bias-corrected ML discrepancy (Equations 36
and 40). The Wald limits use the signed bias-corrected discrepancy
before truncating each endpoint at zero and taking the square root after
division by the model df. The variance combines the first derivative of
the minimized discrepancy with the covariance of the empirical moments.
W2 and W3 also use its curvature after accounting for estimation of the
model parameters (Equations 41–44). The calculation requires raw
continuous data with finite fourth moments. Each row must be one
independent unit, with repeated measures in separate columns. The
interval is asymptotic. Small samples, weak identification and heavy
tails can affect its coverage. An inadmissible solution (e.g., a
negative latent variance) cannot produce an interval here. Lai's
simulation software retained all converged solutions, so coverage among
admissible fits can differ from the published rates. Applications
include other regular, identified mean-and-covariance structure models
under these assumptions.

## References

Lai, K. (2020). Better confidence intervals for RMSEA in growth models
given nonnormal data. *Structural Equation Modeling: A Multidisciplinary
Journal, 27*(2), 255–274.
[doi:10.1080/10705511.2019.1643246](https://doi.org/10.1080/10705511.2019.1643246)

## See also

[`ci_rmsea`](https://yelleknek.github.io/DMAR/reference/ci_rmsea.md),
[`sem_fit_measures`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md)

## Examples

``` r
model <- "i =~ 1*t1 + 1*t2 + 1*t3 + 1*t4
          s =~ 0*t1 + 1*t2 + 2*t3 + 3*t4"
fit <- lavaan::growth(model, data = lavaan::Demo.growth)
sem_fit_growth_ci(fit)
#>  term     value ci_method
#>  ci_lower 0.000 W3       
#>  rmsea    0.039 W3       
#>  ci_upper 0.082 W3       
#> 
#> Confidence level: 90%
```
