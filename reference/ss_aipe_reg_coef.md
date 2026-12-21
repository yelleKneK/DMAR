# Sample Size Planning for a Single Regression Coefficient (AIPE)

Plan total sample size for an interval for a regression coefficient
under random multivariate-normal sampling. The default plans for the
mean width of the ordinary slope interval in the units of the data.
Supply `assurance` to target the chance that a realized interval meets
the requested width, or `noncentral = TRUE` for the standardized slope.

## Usage

``` r
ss_aipe_reg_coef(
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
  noncentral = FALSE,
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

  Population value of \\\rho^2\_{Y \cdot X_1, \ldots, X_p}\\, the
  squared multiple correlation of the outcome *Y* with all *p*
  predictors.

- true_R2_j_X_without_j:

  Population value of \\\rho^2\_{X_j \cdot X\_{-j}}\\, the squared
  multiple correlation when the *j*th predictor is regressed on the
  remaining \\p - 1\\ predictors. Quantifies the multicollinearity faced
  by the targeted coefficient.

- p:

  The number of predictor variables.

- true_reg_coef_j:

  Population value \\\beta_j\\ of the regression coefficient for the
  *j*th predictor, the predictor of interest, on the scale `true_sd_Y`
  and `true_sd_X` describe: with both 1 it is the standardized
  coefficient, and otherwise the unstandardized one, the standardized
  coefficient times `true_sd_Y / true_sd_X` (Kelley & Maxwell, 2003, p.
  316); \\b_j\\ is its sample estimate. On the covariance structure path
  it may be left out; when it is given it must equal the coefficient the
  correlations imply on that scale.

- width:

  Desired (full) width of the two-sided confidence interval on
  \\\beta_j\\.

- which_width:

  Which portion of the confidence interval `width` refers to. Only
  `"Full"` (or an abbreviation of it, such as `"F"`) is currently
  implemented; `"Lower"`, `"Upper"`, and their abbreviations are
  refused.

- true_sd_Y:

  Population standard deviation of *Y*, which with `true_sd_X` sets the
  scale of the coefficient and of `width`.

- true_sd_X:

  Population standard deviation of the *j*th predictor.

- true_cor_XX:

  Population correlation matrix for the *p* predictor variables. If
  supplied with `true_cor_YX`, `true_R2_Y_X` and `true_R2_j_X_without_j`
  are derived from the covariance structure. With one predictor it is
  `matrix(1)` (or the number 1), and `p` and `which_predictor` are then
  1 when not given.

- true_cor_YX:

  Length-*p* vector of population correlations between *Y* and the *p*
  predictors.

- which_predictor:

  Which of the *p* predictors is the targeted coefficient.

- noncentral:

  If `TRUE`, plans for the noncentral *t* interval for the standardized
  coefficient (Kelley, 2007a), the interval of
  [`ci_src`](https://yelleknek.github.io/DMAR/reference/ci_src.md). If
  `FALSE` (the default), plans for the central *t* interval for the
  coefficient in the units of the data, the interval of
  [`ci_rc`](https://yelleknek.github.io/DMAR/reference/ci_rc.md), even
  when both standard deviations are 1; the central interval for the
  standardized coefficient is planned by
  [`ss_aipe_src`](https://yelleknek.github.io/DMAR/reference/ss_aipe_src.md)
  with `noncentral = FALSE`. The noncentral path requires
  `true_sd_Y = true_sd_X = 1` (*i.e.*, a standardized solution).

- alpha_lower:

  Type I error rate for the lower confidence limit, at least 1e-9 and at
  most .5. A tail area below 1e-9 is refused: the noncentral *t* limits
  lose accuracy there, and the central plan keeps the same floor.

- alpha_upper:

  Type I error rate for the upper confidence limit, at least 1e-9 and at
  most .5.

- conf_level:

  Nominal confidence level (i.e., \\1 - \alpha\\, where \\\alpha\\ is
  the Type I error rate). Default `0.95`. Mutually exclusive with
  `alpha_lower` and `alpha_upper`. A level above .999999998, whose tail
  areas are below 1e-9, is refused. A numeric level must be greater than
  0 and less than 1.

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

**Calling conventions.** The function offers several mutually exclusive
ways to supply the population information needed to plan \\N\\; the user
picks the one most aligned with their available planning values. Specify
exactly one of:

- *Covariance structure path.* Supply `true_cor_XX` and `true_cor_YX`
  along with `which_predictor`. The function derives \\\rho^2\_{Y \cdot
  X}\\ and \\\rho^2\_{X_j \cdot X\_{-j}}\\ (the values of `true_R2_Y_X`
  and `true_R2_j_X_without_j`) from the covariance structure, and the
  population coefficient \\\beta_j\\, the *j*th element of
  \\R\_{XX}^{-1} r\_{XY}\\ (\\R\_{XX}\\ is `true_cor_XX` and \\r\_{XY}\\
  is `true_cor_YX`) times `true_sd_Y / true_sd_X`, against which a
  supplied `true_reg_coef_j` is checked.

- *Squared multiple correlations path.* Supply `true_R2_Y_X`,
  `true_R2_j_X_without_j`, `p`, and `true_reg_coef_j` directly when the
  user already has these planning values from prior research and does
  not need to specify the full covariance structure.

- *Standardized solution.* For the `noncentral = TRUE` path, set
  `true_sd_Y = true_sd_X = 1`; the result returns the standardized
  regression coefficient sample size.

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
matrix has a different width distribution.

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
the requested mean or probability.
[`ss_aipe_src`](https://yelleknek.github.io/DMAR/reference/ss_aipe_src.md)
supports either interval on that standardized scale.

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

## References

Kelley, K. (2007a). Confidence intervals for standardized effect sizes:
Theory, application, and implementation. *Journal of Statistical
Software, 20*(8), 1–24.
[doi:10.18637/jss.v020.i08](https://doi.org/10.18637/jss.v020.i08)

Kelley, K. (2007b). Methods for the behavioral, educational, and social
sciences: An R package. *Behavior Research Methods, 39*(4), 979–984.
[doi:10.3758/BF03192993](https://doi.org/10.3758/BF03192993)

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

Maxwell, S. E., Kelley, K., & Rausch, J. R. (2008). Sample size planning
for statistical power and accuracy in parameter estimation. *Annual
Review of Psychology, 59*, 537–563.
[doi:10.1146/annurev.psych.59.103006.093735](https://doi.org/10.1146/annurev.psych.59.103006.093735)

## See also

[`ss_aipe_reg_coef_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reg_coef_sensitivity.md),
[`ci_nc_t`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md)

[`design_consequences`](https://yelleknek.github.io/DMAR/reference/design_consequences.md)
for what a chosen design delivers: power, the Type S (sign) and Type M
(exaggeration) errors of the significance filter, and the expected
confidence interval width.

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# 1. Covariance structure path: supply the population correlation
#    matrix and the population YX cross-correlations. Five predictors
#    in an exchangeable structure (all pairwise correlations 0.5,
#    all Y-X correlations 0.3).
true_cor_YX <- c(0.3, 0.3, 0.3, 0.3, 0.3)
true_cor_XX <- rbind(
  c(1, 0.5, 0.5, 0.5, 0.5), c(0.5, 1, 0.5, 0.5, 0.5),
  c(0.5, 0.5, 1, 0.5, 0.5), c(0.5, 0.5, 0.5, 1, 0.5),
  c(0.5, 0.5, 0.5, 0.5, 1)
)

# Closed-form (central t) planning, targeting the first predictor's
# standardized coefficient.
ss_aipe_reg_coef(
  width = 0.10, which_width = "Full",
  true_sd_Y = 1, true_sd_X = 1,
  true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
  which_predictor = 1, noncentral = FALSE,
  conf_level = 0.95
)
#>  term        value
#>  necessary_N 2186 
#> 
#> Confidence level: 95%

# With an assurance of .85: the smallest N at which the realized
# interval is no wider than 0.10 with probability at least .85. The
# last row is that probability at the returned N, computed exactly.
ss_aipe_reg_coef(
  width = 0.10, which_width = "Full",
  true_sd_Y = 1, true_sd_X = 1,
  true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
  which_predictor = 1, noncentral = FALSE,
  conf_level = 0.95, assurance = 0.85
)
#>  term               value
#>  necessary_N        2281 
#>  assurance          0.850
#>  assurance_attained 0.850
#> 
#> Confidence level: 95%
#> 
#> Assurance method: analytic; assurance_attained is the exact probability that the interval is no wider than the width

# The noncentral t interval for the standardized coefficient. Required
# N differs at small to moderate samples.
ss_aipe_reg_coef(
  width = 0.10, which_width = "Full",
  true_sd_Y = 1, true_sd_X = 1,
  true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
  which_predictor = 1, noncentral = TRUE,
  conf_level = 0.95
)
#>  term        value
#>  necessary_N 2190 
#> 
#> Confidence level: 95%

# With assurance its default plan is the approximation that MBESS uses,
# which does not compute the probability it attains; by simulation, the
# smallest N at which the estimated probability is at least .85. G = 2000
# keeps the example quick; a reported plan deserves the default G = 20000.
ss_aipe_reg_coef(
  width = 0.10, true_cor_XX = true_cor_XX,
  true_cor_YX = true_cor_YX, which_predictor = 1,
  noncentral = TRUE, assurance = 0.85
)
#>  term               value
#>  necessary_N        2240 
#>  assurance          0.850
#>  assurance_attained <NA> 
#> 
#> Confidence level: 95%
#> 
#> Assurance method: analytic; the plan is the published approximation, which does not compute the probability that the interval is no wider than the width (assurance_attained is NA) and can attain less than the assurance. method = "simulation" computes it and returns the smallest plan that attains it
plan <- ss_aipe_reg_coef(
  width = 0.10, true_cor_XX = true_cor_XX,
  true_cor_YX = true_cor_YX, which_predictor = 1,
  noncentral = TRUE, assurance = 0.85,
  method = "simulation",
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

# 2. Squared multiple correlations path: when the user has planning
#    values for true_R2_Y_X and true_R2_j_X_without_j directly (e.g.,
#    from a prior power analysis), without specifying the full
#    covariance structure. true_reg_coef_j is required on this path.
ss_aipe_reg_coef(
  true_R2_Y_X = 0.30, true_R2_j_X_without_j = 0.20,
  p = 5, true_reg_coef_j = 0.25,
  width = 0.15, which_width = "Full",
  true_sd_Y = 1, true_sd_X = 1,
  noncentral = FALSE, conf_level = 0.95
)
#>  term        value
#>  necessary_N 606  
#> 
#> Confidence level: 95%

# 3. One predictor: its correlation matrix is matrix(1), and p and
#    which_predictor follow from it.
ss_aipe_reg_coef(width = 0.20, true_cor_XX = matrix(1), true_cor_YX = 0.4)
#>  term        value
#>  necessary_N 328  
#> 
#> Confidence level: 95%
```
