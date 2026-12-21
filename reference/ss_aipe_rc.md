# Sample Size Necessary for the Accuracy in Parameter Estimation Approach for an Unstandardized Regression Coefficient of Interest

Plan the total sample size for the ordinary central t interval around a
regression slope in the units of the data. Both methods target its mean
width or the probability that its width meets the requested limit.

## Usage

``` r
ss_aipe_rc(
  true_R2_Y_X = NULL,
  true_R2_j_X_without_j = NULL,
  p = NULL,
  true_reg_coef_j = NULL,
  width,
  which_width = "Full",
  true_sd_Y = 1,
  true_sd_X = 1,
  true_cor_XX = NULL,
  true_cor_YX = NULL,
  which_predictor = NULL,
  alpha_lower = NULL,
  alpha_upper = NULL,
  conf_level = 0.95,
  assurance = NULL,
  method = "analytic",
  G = 20000L,
  seed = NULL
)
```

## Arguments

- true_R2_Y_X:

  Population value of the squared multiple correlation coefficient

- true_R2_j_X_without_j:

  Population value of the squared multiple correlation coefficient
  predicting the *j*th predictor variable from the remaining *p*-1
  predictor variables

- p:

  The number of predictor variables

- true_reg_coef_j:

  The population regression coefficient for the *j*th predictor variable
  (i.e., the predictor of interest), in the units `true_sd_Y` and
  `true_sd_X` describe: the standardized coefficient times
  `true_sd_Y / true_sd_X`. On the covariance structure path it may be
  left out; when it is given it must equal that value (see
  [`ss_aipe_reg_coef`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reg_coef.md))

- width:

  The desired width of the confidence interval

- which_width:

  Which Width (`"Full"`, `"Lower"`, or `"Upper"`) the width refers to
  (at present, only `"Full"` can be specified)

- true_sd_Y:

  The population standard deviation of *Y* (i.e., the dependent
  variable)

- true_sd_X:

  The population standard deviation of the *j*th *X* variable (i.e., the
  predictor variable of interest)

- true_cor_XX:

  Population correlation matrix for the *p* predictor variables

- true_cor_YX:

  Population *p* length vector of correlation between the dependent
  variable (*Y*) and the *p* independent variables

- which_predictor:

  Identifies which of the *p* predictors is of interest

- alpha_lower:

  Type I error rate for the lower confidence interval limit, at least
  1e-9 and at most .5; a tail area below 1e-9 is refused, as in
  [`ss_aipe_reg_coef`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reg_coef.md)

- alpha_upper:

  Type I error rate for the upper confidence interval limit, at least
  1e-9 and at most .5

- conf_level:

  Nominal confidence level (default `0.95`) for the computed interval; a
  level above .999999998, whose tail areas are below 1e-9, is refused. A
  numeric level must be greater than 0 and less than 1.

- assurance:

  Optional probability, greater than .5 and below one, that the realized
  full interval is no wider than `width`. The default `NULL` targets the
  mean full width over repeated studies.

- method:

  Use `"analytic"` (default) for calculation from the model or
  `"simulation"` to estimate the target from realized interval widths.

- G:

  Number of generated studies at each sample size for
  `method = "simulation"`. The default is 20,000 and the minimum is 100.
  The same underlying random draws are used across sample sizes.

- seed:

  Optional whole-number seed for the simulation. A supplied seed
  restores the caller's random-number state when the function returns.

## Value

A fitted table with the total sample size in the `necessary_N` row.
Assurance plans include `assurance` and `assurance_attained`. A
published approximation that does not evaluate the probability reports
`NA`. Simulated plans also report `G`. A simulated mean-width plan
reports `mean_ci_width` and its Monte Carlo standard error in the
`mean_width_mc_se` attribute. For assured simulations the standard error
is in `assurance_mc_se`. The `planning_method` attribute records the
computation. The `assurance_method` and `assurance_probability`
attributes are retained on assurance plans.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

For the usual central t interval, assume independent observations from a
multivariate normal population, random predictors, and independent
normal errors of constant variance. Let \\\nu=N-p-1\\, and let
\\K=(\sigma_Y/\sigma\_{X_j})^2(1-\rho^2_Y)/(1-\rho^2_j)\\, where
\\\rho^2_j\\ is the squared multiple correlation of the target predictor
with the other predictors. Write \\q\\ for the sum of the two positive t
critical values. The realized full width is distributed as \\q\sqrt{K
F/(\nu+1)}\\, with \\F\sim F\_{\nu,\nu+1}\\. Its exact mean is
\\q\sqrt{K/\nu}\\. The analytic assurance calculation evaluates the F
distribution function. Simulation draws from this same width
distribution. Inference conditional on a particular fixed predictor
matrix has a different width distribution. The assurance search starts
at the mean-width plan from the chosen method. See
[`ss_aipe_reg_coef`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reg_coef.md)
for the inputs and the assumptions.

## Note

This function calls upon `ss_aipe_reg_coef` in DMAR but has a different
naming scheme. See `ss_aipe_reg_coef` for more details.

## References

Kelley, K., & Maxwell, S. E. (2003). Sample size for multiple
regression: Obtaining regression coefficients that are accurate, not
simply significant. *Psychological Methods, 8*(3), 305–321.
[doi:10.1037/1082-989X.8.3.305](https://doi.org/10.1037/1082-989X.8.3.305)

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge. (See Chapter 4 on individual comparisons of means and
Chapter 6 on trend analysis.)

## See also

[`ss_aipe_reg_coef_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reg_coef_sensitivity.md),
[`ci_nc_t`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md),
[`ss_aipe_reg_coef`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reg_coef.md),
[`ss_aipe_src`](https://yelleknek.github.io/DMAR/reference/ss_aipe_src.md)

[`design_consequences`](https://yelleknek.github.io/DMAR/reference/design_consequences.md)
for what a chosen design delivers: power, the Type S (sign) and Type M
(exaggeration) errors of the significance filter, and the expected
confidence interval width.

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# Exchangeable correlation structure
true_cor_YX <- c(0.3, 0.3, 0.3, 0.3, 0.3)
true_cor_XX <- rbind(
  c(1, 0.5, 0.5, 0.5, 0.5), c(0.5, 1, 0.5, 0.5, 0.5), c(
    0.5, 0.5, 1, 0.5,
    0.5
  ),
  c(0.5, 0.5, 0.5, 1, 0.5), c(0.5, 0.5, 0.5, 0.5, 1)
)

ss_aipe_rc(
  width = 0.1, which_width = "Full", true_sd_Y = 1, true_sd_X = 1,
  true_cor_XX = true_cor_XX,
  true_cor_YX = true_cor_YX, which_predictor = 1, conf_level = 1 - 0.05
)
#>  term        value
#>  necessary_N 2186 
#> 
#> Confidence level: 95%

# The smallest N at which the interval is no wider than .1 with
# probability at least .85; the last row is that probability.
ss_aipe_rc(
  width = 0.1, which_width = "Full", true_sd_Y = 1, true_sd_X = 1,
  true_cor_XX = true_cor_XX,
  true_cor_YX = true_cor_YX, which_predictor = 1, conf_level = 1 - 0.05,
  assurance = 0.85
)
#>  term               value
#>  necessary_N        2281 
#>  assurance          0.850
#>  assurance_attained 0.850
#> 
#> Confidence level: 95%
#> 
#> Assurance method: analytic; assurance_attained is the exact probability that the interval is no wider than the width

# In the units of the data (Y with standard deviation 10, the predictor
# with standard deviation 2), a width of .1 * 10 / 2 gives the same plan.
ss_aipe_rc(
  width = 0.5, true_sd_Y = 10, true_sd_X = 2, true_cor_XX = true_cor_XX,
  true_cor_YX = true_cor_YX, which_predictor = 1, assurance = 0.85
)
#>  term               value
#>  necessary_N        2281 
#>  assurance          0.850
#>  assurance_attained 0.850
#> 
#> Confidence level: 95%
#> 
#> Assurance method: analytic; assurance_attained is the exact probability that the interval is no wider than the width
```
