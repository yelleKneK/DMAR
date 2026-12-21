# Paired Confidence Intervals for RMSEA and CFI Differences

Estimates the population difference between the fit indices of two
models fitted to the same independent cases or sample covariance. Either
model may be misspecified. A positive RMSEA difference and a negative
CFI difference indicate worse fit of the first model on the
corresponding index.

## Usage

``` r
sem_fit_difference_ci(
  fit_a,
  fit_b,
  baseline = NULL,
  moment_covariance = c("empirical", "normal"),
  method = c("bias_corrected", "wald"),
  conf_level = 0.95
)
```

## Arguments

- fit_a, fit_b:

  Admissible single-group normal-likelihood ML covariance structure fits
  on the same continuous variables. The models may be nonnested. Free
  parameters must be locally identified and unconstrained.

- baseline:

  Optional fit of the common CFI baseline on the same data. The default
  independence model estimates all manifest variances freely.

- moment_covariance:

  `"empirical"` uses the observed fourth moments of the complete raw
  cases. `"normal"` assumes multivariate normality and can also use a
  fit to a supplied covariance matrix.

- method:

  `"bias_corrected"` gives the Wald interval with the second-order
  correction to each discrepancy in Lai (2020) and its accompanying R
  code. `"wald"` uses the uncorrected ML discrepancies.

- conf_level:

  Nominal confidence level for each two-sided interval.

## Value

A fitted table with the point estimate, paired standard error,
confidence interval, and status for each A-minus-B contrast. The
`discrepancies` attribute records the raw and adjusted ML discrepancy
for each candidate and the baseline.

## Details

With discrepancies \\F_A,F_B,F_Z\\, the contrasts are
\\\sqrt{F_A/df_A}-\sqrt{F_B/df_B}\\ and \\(F_B-F_A)/F_Z\\. The
discrepancy bias correction subtracts \\tr(Q\Gamma)/(2N)\\, where \\Q\\
is the Hessian of the minimized discrepancy with respect to the unique
covariance moments. The candidate discrepancies are bounded below by
zero. The gradients of the two model discrepancies and the common
baseline act on the same moment covariance.

If either candidate is at the RMSEA boundary, the point contrast is
retained and its ordinary differentiable Wald interval is unavailable. A
nonpositive baseline discrepancy leaves CFI undefined. Finite gradients
and a positive sampling variance are required for each reported
interval. Raw data and a common sample are required for an empirical
fourth-moment calculation. The analysis concerns covariance models with
positive df, complete continuous observations and random variables.
Models with a mean structure, weights, clusters, equality or inequality
restrictions, or categorical estimators require extensions.

## References

Lai, K. (2020). Confidence interval for RMSEA or CFI difference between
nonnested models. *Structural Equation Modeling, 27*, 16–32.
[doi:10.1080/10705511.2019.1631704](https://doi.org/10.1080/10705511.2019.1631704)

## Examples

``` r
d <- lavaan::HolzingerSwineford1939
a <- lavaan::cfa("v =~ x1+x2+x3+x4+x5+x6", data = d)
b <- lavaan::cfa("v =~ x1+x2+x3; t =~ x4+x5+x6", data = d)
sem_fit_difference_ci(a, b)
#>  term             estimate se    ci_lower ci_upper status method        
#>  rmsea_difference 0.104    0.025 0.054    0.154    ok     bias_corrected
#>  cfi_difference   -0.119   0.030 -0.178   -0.060   ok     bias_corrected
#>  moment_covariance
#>  empirical        
#>  empirical        
#> 
#> Confidence level: 95%
```
