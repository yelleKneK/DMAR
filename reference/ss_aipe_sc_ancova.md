# Sample Size Planning From the AIPE Perspective for Standardized ANCOVA Contrasts

Sample size planning from the accuracy in parameter estimation (AIPE)
perspective for standardized ANCOVA contrasts.

## Usage

``` r
ss_aipe_sc_ancova(
  true_contrast = NULL,
  true_sd_anova = NULL,
  true_sd_ancova = NULL,
  true_std_contrast = NULL,
  true_sd_ratio = NULL,
  true_cor = NULL,
  divisor = "s_ancova",
  c_weights,
  width,
  conf_level = 0.95,
  alpha_lower = NULL,
  alpha_upper = NULL,
  assurance = NULL,
  method = "analytic",
  G = 10000L,
  seed = NULL
)
```

## Arguments

- true_contrast:

  The population unstandardized ANCOVA (adjusted) contrast

- true_sd_anova:

  The population error standard deviation of the ANOVA model

- true_sd_ancova:

  The population error standard deviation of the ANCOVA model

- true_std_contrast:

  The population standardized ANCOVA (adjusted) contrast

- true_sd_ratio:

  The ratio of `true_sd_ancova` over `true_sd_anova`, greater than 0 and
  at most 1

- true_cor:

  The population correlation coefficient between the response and the
  covariate

- divisor:

  Which error standard deviation to be used in standardizing the
  contrast; the value can be either `"s_ancova"` or `"s_anova"`

- c_weights:

  Contrast weights

- width:

  The desired full width of the obtained confidence interval

- conf_level:

  Nominal confidence level. Default is `.95`, which gives a symmetric
  two-sided interval, the interval
  [`ci_sc_ancova`](https://yelleknek.github.io/DMAR/reference/ci_sc_ancova.md)
  reports. A level above .999999998, whose tail areas are below 1e-9, is
  refused. A numeric level must be greater than 0 and less than 1.

- alpha_lower, alpha_upper:

  The lower-tail and upper-tail Type I error rates, an alternative to
  `conf_level` (give `conf_level = NULL` with them).
  [`ci_sc_ancova`](https://yelleknek.github.io/DMAR/reference/ci_sc_ancova.md)
  reports intervals with equal tail areas only, so the two must be
  equal, and `alpha_lower = alpha_upper = a` plans the interval of
  `conf_level = 1 - 2a`. Unequal values are refused with a condition of
  class `dmar_argument_invalid`: they would plan for an interval no DMAR
  function reports. Each must be at least 1e-9: below it the noncentral
  *t* limits lose accuracy (see "Small tail areas" in
  [`ci_nc_t`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md)).

- assurance:

  Requested probability that the full interval width is at most `width`.
  Supply a value greater than .5 and less than 1, with tail area
  `(1 - assurance)/2` at least 1e-9. With `NULL`, the target is the mean
  full width across repeated studies.

- method:

  `"analytic"` or `"simulation"`. The default is analytic for mean width
  and simulation for assurance. The analytic mean uses the interval
  width at the population planning values. Analytic assurance uses the
  published approximation of Lai and Kelley (2012). Simulation estimates
  the requested target from repeated ANCOVA samples.

- G:

  Number of simulated data sets per candidate sample size, at least 100
  (default 10000). Supply it only for `method = "simulation"`.

- seed:

  Optional whole-number seed for the simulation. A supplied seed
  restores the caller's random number state on exit. With `NULL`, the
  simulation draws from the current stream.

## Value

A table with `necessary_n_per_group` in the `term` column and the
selected number per group in `value`. The `planning_method` attribute
records the method. A simulated mean-width plan also reports
`mean_ci_width` and `G`, with the Monte Carlo standard error in the
`mean_width_mc_se` attribute. An assurance plan reports `assurance` and
`assurance_attained`. For the published approximation the latter is
`NA`. Simulated assurance also reports `G`, with its Monte Carlo
standard error in `assurance_mc_se`. The attributes `assurance_method`
and `assurance_probability` describe how the assurance calculation was
performed.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

The sample size planning method this function is based on is developed
in the context of simple (i.e., one-response-one-covariate) ANCOVA model
and randomized design (i.e., same population covariate mean across
groups).

An ANCOVA contrast can be standardized in at least two ways: (a) divided
by the error standard deviation of the ANOVA model, (b) divided by the
error standard deviation of the ANCOVA model. This function can be used
to analyze both types of standardized ANCOVA contrasts.

Not all of the effect size arguments need to be specified. When
`divisor="s_ancova"` the input is either (a) `true_std_contrast`, or (b)
`true_contrast` (the unstandardized ANCOVA contrast) and
`true_sd_ancova`. When `divisor="s_anova"`, the valid input combinations
are (a) `true_std_contrast` and `true_sd_ratio`; (b) `true_std_contrast`
and `true_cor`; or (c) `true_contrast`, `true_sd_anova`, and
`true_sd_ancova`. With `divisor = "s_anova"` the ratio of the two
standard deviations, \\\sqrt{1 - \rho^2}\\, must be greater than 0 and
at most 1, as it is in every population (a covariate cannot raise the
error variance), so `true_cor` of 1 or -1 is refused there.

**The interval planned for.** The plan is for the interval of
[`ci_sc_ancova`](https://yelleknek.github.io/DMAR/reference/ci_sc_ancova.md):
the limits for the noncentrality parameter of a noncentral *t* on \\N -
J - 1\\ degrees of freedom at the observed *t* of the adjusted contrast,
carried back to the scale of the standardized contrast by the standard
error \\\sqrt{C/n + (\sum_j c_j \bar{X}\_j)^2 / SS\_{W,X}}\\, with \\C =
\sum_j c_j^2\\, \\\bar{X}\_j\\ the covariate means, and \\SS\_{W,X}\\
the within-group sum of squares of the covariate (and, for the divisor
`"s_anova"`, by the ratio \\s\_{ANCOVA}/s\_{ANOVA}\\). For the analytic
mean-width plan, the interval is evaluated at the population planning
values with equal covariate means (Lai & Kelley, 2012, Equations 21 and
28). This approximates its repeated-sampling mean width. For analytic
assurance, the published procedure substitutes a quantile of the
absolute noncentral *t* statistic. It omits the random covariate
imbalance and treats the standard deviation ratio as known. The achieved
probability can fall below the requested assurance.

Simulation uses equal-sized randomized groups, a single normally
distributed covariate with the same distribution in every group, a
common slope, and independent normal errors with constant variance. It
samples the sufficient statistics for the interval from
[`ci_sc_ancova`](https://yelleknek.github.io/DMAR/reference/ci_sc_ancova.md),
including the realized covariate imbalance and, for `"s_anova"`, the
sampled standard deviation ratio. The same random draws are used across
candidate group sizes. The mean-width search targets the average
simulated width. The assurance search starts at the analytic mean-width
plan and targets the proportion of widths at or below the requested
width. With the residual SD as divisor, one residual degree of freedom
gives infinite mean width. A simulated mean-width plan excludes that
design. A mean width with infinite variance has no Monte Carlo standard
error. Very small width targets can require sample sizes beyond the
numerical precision of the noncentral limits. The search is bounded at
\\2^{53}\\ per group. Assess a selected design independently with
[`ss_aipe_sc_ancova_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_sc_ancova_sensitivity.md)
and a fresh seed.

## References

Kelley, K. (2007). Confidence intervals for standardized effect sizes:
Theory, application, and implementation. *Journal of Statistical
Software, 20*(8), 1–24.
[doi:10.18637/jss.v020.i08](https://doi.org/10.18637/jss.v020.i08)

Kelley, K., & Rausch, J. R. (2006). Sample size planning for the
standardized mean difference: Accuracy in parameter estimation via
narrow confidence intervals. *Psychological Methods, 11*(4), 363–385.
[doi:10.1037/1082-989X.11.4.363](https://doi.org/10.1037/1082-989X.11.4.363)

Lai, K., & Kelley, K. (2012). Accuracy in parameter estimation for
ANCOVA and ANOVA contrasts: Sample size planning via narrow confidence
intervals. *British Journal of Mathematical and Statistical Psychology,
65*, 350–370.
[doi:10.1111/j.2044-8317.2011.02029.x](https://doi.org/10.1111/j.2044-8317.2011.02029.x)

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge. (See Chapter 9.)

Steiger, J. H., & Fouladi, R. T. (1997). Noncentrality interval
estimation and the evaluation of statistical models. In L. L. Harlow, S.
A. Mulaik, & J. H. Steiger (Eds.), *What if there were no significance
tests?* (pp. 221–257). Mahwah, NJ: Lawrence Erlbaum.

## See also

[`ss_aipe_sc`](https://yelleknek.github.io/DMAR/reference/ss_aipe_sc.md),
[`ss_aipe_sc_ancova_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_sc_ancova_sensitivity.md)

[`design_consequences`](https://yelleknek.github.io/DMAR/reference/design_consequences.md)
for what a chosen design delivers: power, the Type S (sign) and Type M
(exaggeration) errors of the significance filter, and the expected
confidence interval width.

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
ss_aipe_sc_ancova(true_std_contrast = 0.8, width = 0.5, c_weights = c(
  0.5,
  0.5, 0, -1
))
#>  term                  value
#>  necessary_n_per_group 98   
#> 
#> Confidence level: 95%

ss_aipe_sc_ancova(
  true_std_contrast = 0.8, true_sd_ratio = 0.6, width = 0.5,
  c_weights = c(0.5, 0.5, 0, -1), divisor = "s_anova"
)
#>  term                  value
#>  necessary_n_per_group 39   
#> 
#> Confidence level: 95%

ss_aipe_sc_ancova(
  true_std_contrast = 0.5, true_cor = 0.4, width = 0.3,
  c_weights = c(0.5, 0.5, 0, -1), divisor = "s_anova"
)
#>  term                  value
#>  necessary_n_per_group 221  
#> 
#> Confidence level: 95%

# Request the published analytical assurance plan explicitly.
ss_aipe_sc_ancova(
  true_std_contrast = 0.5, c_weights = c(1, -1), width = 0.5,
  assurance = 0.80, method = "analytic"
)
#>  term                  value
#>  necessary_n_per_group 129  
#>  assurance             0.800
#>  assurance_attained    <NA> 
#> 
#> Confidence level: 95%
#> 
#> Assurance method: analytic; the plan is the published approximation, which does not compute the probability that the interval is no wider than the width (assurance_attained is NA) and can attain less than the assurance. method = "simulation" computes it and returns the smallest plan that attains it
# Estimate a mean full width from randomized ANCOVA studies.
ss_aipe_sc_ancova(
  true_std_contrast = 0.5, c_weights = c(1, -1), width = 0.5,
  method = "simulation", G = 500L, seed = 113
)
#>  term                  value
#>  necessary_n_per_group 128  
#>  mean_ci_width         0.499
#>  G                     500  
#> 
#> Confidence level: 95%
```
