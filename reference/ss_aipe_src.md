# Sample Size Necessary for the Accuracy in Parameter Estimation Approach for a Standardized Regression Coefficient of Interest

Plan total sample size for the mean width of a confidence interval for a
sample-standardized regression coefficient, or for the chance of
obtaining a sufficiently narrow interval when `assurance` is specified.

## Usage

``` r
ss_aipe_src(
  true_R2_Y_X = NULL,
  true_R2_j_X_without_j = NULL,
  p = NULL,
  true_std_reg_coef_j = NULL,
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
  noncentral = TRUE,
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

- true_std_reg_coef_j:

  Population value of the standardized regression coefficient for the
  *j*th predictor variable (the predictor of interest)

- width:

  The desired width of the confidence interval

- which_width:

  Which width (`"Full"`, `"Lower"`, or `"Upper"`) the width refers to
  (at present, only `"Full"` can be specified)

- true_sd_Y:

  The population standard deviation of *Y* (i.e., the dependent
  variable). It must be 1 (the default): the plan is for the
  standardized coefficient. Use
  [`ss_aipe_rc`](https://yelleknek.github.io/DMAR/reference/ss_aipe_rc.md)
  for the coefficient in the units of the data.

- true_sd_X:

  The population standard deviation of the *j*th *X* variable (i.e., the
  predictor variable of interest). It must be 1 (the default), as
  `true_sd_Y` must.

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

- noncentral:

  `TRUE` (the default) plans for the noncentral *t* interval for the
  standardized coefficient, the interval of
  [`ci_src`](https://yelleknek.github.io/DMAR/reference/ci_src.md);
  `FALSE` plans for the central *t* interval of Kelley and Maxwell
  (2003, Equation 1), the estimate plus and minus the *t* quantiles of
  its two tails times the standard error formed from the two sample
  squared multiple correlations.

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

For the standardized coefficient, each simulated data set is
standardized with its own sample standard deviations. The noncentral
interval inverts the noncentral t distribution at the observed t
statistic; its endpoints use the sample-standardized standard error. Its
nominal coverage relies on treating the sample standard deviations as
fixed in that standard error (Kelley and Maxwell, 2003, pp. 315–316).
The analytic mean-width plan uses the width at the expected sample
squared multiple correlations and the population coefficient. The
analytic noncentral assurance plan repeats that calculation using a
lower confidence limit of the model squared multiple correlation. The
analytic central assurance calculation on sample-standardized data uses
Kelley and Maxwell's Equation 3. These published approximations can miss
the requested mean or probability. `ss_aipe_src` supports either
interval on that standardized scale.

Simulation averages the realized widths for mean-width planning and
counts widths at or below the target for assurance. A full correlation
structure identifies the marginal outcome–predictor correlation. With
summary inputs alone the standardized interval can depend on an unknown
marginal correlation. For two predictors the search checks both
admissible endpoints. For three or more it checks 21 equally spaced
admissible values and uses the largest mean width or the smallest
success probability on that grid. The grid approximates the range of
admissible populations. Validate a final simulated plan under the
intended correlation structure with an independent seed. Assurance
searches that evaluate the probability start at the mean-width plan for
the same method.

## Note

This function calls upon
[`ss_aipe_reg_coef`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reg_coef.md)
in DMAR, which plans the coefficient in the units of the data by
default, but has a different naming scheme. See
[`ss_aipe_reg_coef`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reg_coef.md)
for more details.

## References

Kelley, K., & Maxwell, S. E. (2003). Sample size for multiple
regression: Obtaining regression coefficients that are accurate, not
simply significant. *Psychological Methods, 8*(3), 305–321.
[doi:10.1037/1082-989X.8.3.305](https://doi.org/10.1037/1082-989X.8.3.305)

Kelley, K., & Maxwell, S. E. (2008). Sample size planning with
applications to multiple regression: Power and accuracy for omnibus and
targeted effects. In P. Alasuutari, L. Bickman, & J. Brannen (Eds.),
*The Sage handbook of social research methods* (pp. 166–192). Sage.

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge. (See Chapter 4 on individual comparisons of means and
Chapter 6 on trend analysis.)

## See also

[`ss_aipe_src_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_src_sensitivity.md),
[`ci_src`](https://yelleknek.github.io/DMAR/reference/ci_src.md),
[`ci_reg_coef`](https://yelleknek.github.io/DMAR/reference/ci_reg_coef.md),
[`ci_nc_t`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md),
[`ss_aipe_reg_coef`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reg_coef.md),
[`ss_aipe_rc`](https://yelleknek.github.io/DMAR/reference/ss_aipe_rc.md)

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

ss_aipe_src(
  width = 0.1, which_width = "Full", true_sd_Y = 1, true_sd_X = 1,
  true_cor_XX = true_cor_XX,
  true_cor_YX = true_cor_YX, which_predictor = 1, conf_level = 1 - 0.05
)
#>  term        value
#>  necessary_N 2190 
#> 
#> Confidence level: 95%

# With an assurance of .85: the approximation with a lower confidence
# limit of the squared multiple correlation, and the plan found by
# simulation. G = 2000 keeps the example quick; a reported plan deserves
# the default G = 20000.
ss_aipe_src(
  width = 0.1, true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
  which_predictor = 1, assurance = 0.85
)
#>  term               value
#>  necessary_N        2240 
#>  assurance          0.850
#>  assurance_attained <NA> 
#> 
#> Confidence level: 95%
#> 
#> Assurance method: analytic; the plan is the published approximation, which does not compute the probability that the interval is no wider than the width (assurance_attained is NA) and can attain less than the assurance. method = "simulation" computes it and returns the smallest plan that attains it
plan <- ss_aipe_src(
  width = 0.1, which_width = "Full", true_sd_Y = 1, true_sd_X = 1,
  true_cor_XX = true_cor_XX,
  true_cor_YX = true_cor_YX, which_predictor = 1, conf_level = 1 - 0.05,
  assurance = 0.85, method = "simulation",
  G = 2000, seed = 113
)
plan
#>  term               value
#>  necessary_N        2257 
#>  assurance          0.850
#>  assurance_attained 0.854
#>  G                  2000 
#> 
#> Confidence level: 95%
#> 
#> Assurance method: simulation; assurance_attained is estimated from G = 2000 simulated samples (Monte Carlo SE 0.008)
attr(plan, "assurance_mc_se")
#> [1] 0.007895695

# The central t interval of Kelley and Maxwell (2003, Equation 1): the
# plan without assurance, and with an assurance of .85 by their chi
# square approximation and by simulation.
ss_aipe_src(
  width = 0.1, true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
  which_predictor = 1, noncentral = FALSE
)
#>  term        value
#>  necessary_N 2184 
#> 
#> Confidence level: 95%
ss_aipe_src(
  width = 0.1, true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
  which_predictor = 1, noncentral = FALSE, assurance = 0.85
)
#>  term               value
#>  necessary_N        2258 
#>  assurance          0.850
#>  assurance_attained <NA> 
#> 
#> Confidence level: 95%
#> 
#> Assurance method: analytic; the plan is the published approximation, which does not compute the probability that the interval is no wider than the width (assurance_attained is NA) and can attain less than the assurance. method = "simulation" computes it and returns the smallest plan that attains it
ss_aipe_src(
  width = 0.1, true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
  which_predictor = 1, noncentral = FALSE, assurance = 0.85,
  method = "simulation", G = 2000, seed = 113
)
#>  term               value
#>  necessary_N        2250 
#>  assurance          0.850
#>  assurance_attained 0.851
#>  G                  2000 
#> 
#> Confidence level: 95%
#> 
#> Assurance method: simulation; assurance_attained is estimated from G = 2000 simulated samples (Monte Carlo SE 0.008)
```
