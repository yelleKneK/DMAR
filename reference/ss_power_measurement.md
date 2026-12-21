# Power for a One-Way ICC, Coefficient Alpha, a CV, or Population Omega Squared

Plan an independent-subject design for a prespecified hypothesis, or
check power at a fixed sample size. The method and design differ by
estimand.

## Usage

``` r
ss_power_icc(
  true_icc,
  null_icc,
  k,
  desired_power = 0.85,
  alpha_level = 0.05,
  alternative = "greater",
  specified_N = NULL
)

ss_power_alpha(
  true_alpha,
  null_alpha,
  k,
  desired_power = 0.85,
  alpha_level = 0.05,
  alternative = "greater",
  specified_N = NULL
)

ss_power_cv(
  true_cv,
  null_cv,
  desired_power = 0.85,
  alpha_level = 0.05,
  alternative = "greater",
  specified_N = NULL
)

ss_power_omega_squared(
  true_omega_squared,
  a,
  desired_power = 0.85,
  alpha_level = 0.05,
  specified_N = NULL
)
```

## Arguments

- true_icc, null_icc:

  Alternative and null single-observation ICC for the balanced, one-way
  normal random-intercept model.

- k:

  Number of measurements on each subject for ICC, or parallel items for
  coefficient alpha.

- desired_power:

  Target rejection probability. Default 0.85.

- alpha_level:

  Size of the test. Default 0.05.

- alternative:

  Direction of the alternative on the estimand scale.

- specified_N:

  Optional fixed number of subjects or observations. For one-way omega
  squared the sample is allocated equally across groups.

- true_alpha, null_alpha:

  Alternative and null coefficient alpha for multivariate normal
  parallel items with compound-symmetric covariance.

- true_cv, null_cv:

  Positive coefficients of variation for independent normal observations
  with positive population mean.

- true_omega_squared:

  Population proportion of variance explained by a fixed, balanced
  one-way treatment. The null is zero.

- a:

  Number of equally sized treatment groups.

## Value

A planning table with sample size and achieved power. For the ICC, alpha
and CV tests a search also records power at the preceding sample size.

## Details

The ICC test uses the ratio of the between-subject to within-subject
mean squares. Under ICC \\r\\, divide that ratio by \\(1+(k-1)r)/(1-r)\\
to obtain an F variable with \\N-1\\ and \\N(k-1)\\ degrees of freedom.
For alpha, the Feldt statistic uses \\(1-\alpha_0)/(1-\hat\alpha)\\ and
degrees of freedom \\N-1\\ and \\(N-1)(k-1)\\. The CV test uses the
signed noncentral t statistic \\\sqrt{N}\bar X/S\\, including samples
with nonpositive means. The omega-squared planner uses the one-way
omnibus F test and the population relation
\\f^2=\omega^2/(1-\omega^2)\\.

## References

Donner, A., & Eliasziw, M. (1987). Sample size requirements for
reliability studies. *Statistics in Medicine, 6*, 441–448. Feldt, L. S.,
Woodruff, D. J., & Salih, F. A. (1987). Statistical inference for
coefficient alpha. *Applied Psychological Measurement, 11*, 93–103.

## Examples

``` r
ss_power_icc(true_icc = .60, null_icc = .40, k = 3)
#>  term           value
#>  necessary_N    60   
#>  actual_power   0.854
#>  power_previous 0.849
#>  null_value     0.400
#>  true_value     0.600
#>  alpha_level    0.050
#>  k              3    
ss_power_alpha(true_alpha = .85, null_alpha = .75, k = 5)
#>  term           value
#>  necessary_N    69   
#>  actual_power   0.850
#>  power_previous 0.846
#>  null_value     0.750
#>  true_value     0.850
#>  alpha_level    0.050
#>  k              5    
ss_power_cv(true_cv = .30, null_cv = .45, alternative = "less")
#>  term           value
#>  necessary_N    31   
#>  actual_power   0.853
#>  power_previous 0.841
#>  null_value     0.450
#>  true_value     0.300
#>  alpha_level    0.050
ss_power_omega_squared(.10, a = 3)
#>  term              value 
#>  necessary_N       102   
#>  n_per_group       34    
#>  a                 3     
#>  noncentral_f_parm 11.333
#>  actual_power      0.852 
```
