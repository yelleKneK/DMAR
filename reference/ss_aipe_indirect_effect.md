# Sample Size for AIPE on a Mediated (Indirect) Effect \\ab\\

Determines the sample size needed for the confidence interval on a
mediated effect \\ab\\ (the product of the \\X \to M\\ and \\M \to Y\\
coefficients in a simple three-variable mediation model) to have a
desired mean full width. Choose the interval with `ci_method` and the
sample-size computation with `method`.

## Usage

``` r
ss_aipe_indirect_effect(
  true_std_reg_coef_a,
  true_std_reg_coef_b,
  width,
  method = "analytic",
  conf_level = 0.95,
  max_N = 10000L,
  D = 5000L,
  G = 1000L,
  seed = NULL,
  ci_method = "wald"
)
```

## Arguments

- true_std_reg_coef_a:

  Anticipated population standardized regression coefficient of path
  \\a\\, \\X \to M\\. Numeric scalar in \\(-1, 1)\\.

- true_std_reg_coef_b:

  Anticipated population standardized regression coefficient of path
  \\b\\, \\M \to Y\\ controlling for \\X\\. Numeric scalar in \\(-1,
  1)\\.

- width:

  Desired full width of the confidence interval on \\ab\\.

- method:

  `"analytic"` evaluates the Wald width at the planning values.
  `"simulation"` estimates mean width across fitted studies for either
  interval. The default is analytic for the Wald interval and simulation
  for the Monte Carlo interval.

- conf_level:

  Nominal confidence level (default `0.95`). A numeric level must be
  greater than 0 and less than 1.

- max_N:

  Upper bound on the search over the total sample size; default `10000`.

- D:

  Number of Monte Carlo draws forming the interval within each simulated
  study when `ci_method = "monte_carlo"`; default `5000`. This is the
  same `D` the analysis-stage interval uses (see
  [`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md)),
  and it follows the same rule: at least 10 draws beyond each limit,
  which is 400 at the 95 percent level (see
  [`dmar_bootstrap`](https://yelleknek.github.io/DMAR/reference/dmar_bootstrap.md)).
  A smaller value is refused unless
  `options(dmar.bootstrap_exploratory = TRUE)` is set. Used only for the
  Monte Carlo interval.

- G:

  The number of data sets generated at each candidate sample size when
  `method = "simulation"`; default `1000`. The mean simulated width
  carries a simulation error of about its standard deviation over
  \\\sqrt{G}\\; raise `G` for a sharper answer.

- seed:

  Optional integer seed for the Monte Carlo method, used locally (the
  caller's random number generator state is restored on exit). Default
  `NULL` draws the Monte Carlo replications from the current random
  number stream, which advances that stream.

- ci_method:

  `"wald"` (default) for the symmetric delta-method interval, or
  `"monte_carlo"` for quantiles of products of draws from the estimated
  path coefficient distributions.

## Value

A `data.frame` with rows for the recommended sample size
(`necessary_N`), the expected CI width at that size (`expected_width`),
and the inputs echoed back: the planning values `true_std_reg_coef_a`
and `true_std_reg_coef_b`, their product `true_std_indirect_effect` (the
standardized indirect effect \\ab\\), `width`, and `conf_level`. The
attributes `planning_method` and `ci_method` identify the computation
and the interval. For a Monte Carlo interval the result also records the
within-study draw count; see
[`dmar_bootstrap`](https://yelleknek.github.io/DMAR/reference/dmar_bootstrap.md).

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

**The mediation model.** The simple mediator model is \$\$M = \alpha_1 +
a X + \varepsilon_M,\$\$ \$\$Y = \alpha_2 + c' X + b M +
\varepsilon_Y,\$\$ with the indirect (mediated) effect of \\X\\ on \\Y\\
through \\M\\ equal to \\ab\\ (MacKinnon, Lockwood, Hoffman, West, &
Sheets, 2002). Both methods plan on the standardized scale with no
direct effect: the planning population takes \\X\\, \\M\\, and \\Y\\
with unit variances and \\c' = 0\\, so `true_std_reg_coef_a` and
`true_std_reg_coef_b` are the standardized paths \\a\\ and \\b\\.

**The closed form.** Under the planning population the sampling variance
of \\\hat a\\ is \\(1 - a^2)/(N - 2)\\. In the equation for \\Y\\ the
mediator is regressed alongside \\X\\, with which it is correlated at
\\a\\, so the sampling variance of \\\hat b\\ carries the variance
inflation factor \\1/(1 - a^2)\\: \$\$\mathrm{Var}(\hat b) \\=\\
\frac{1 - b^2}{(N - 3)(1 - a^2)}.\$\$ The estimators come from two
separate equations and are uncorrelated, so the delta method (Sobel,
1982) standard error of the product is \$\$\mathrm{SE}(\hat a \hat b)
\\=\\ \sqrt{\\a^2 \mathrm{Var}(\hat b) + b^2 \mathrm{Var}(\hat
a)\\},\$\$ and the closed form returns the smallest \\N\\ at which the
Wald width \\2 z\_{1 - \alpha/2}\\ \mathrm{SE}(\hat a \hat b)\\ is at or
below `width`. This approximates mean width by using population planning
values in the standard error.

With `method = "simulation"`, each generated data set is fit with both
mediation regressions. The Wald interval uses the fitted delta method
standard error (Sobel, 1982). The Monte Carlo interval uses quantiles of
products of draws from the fitted path distributions (MacKinnon,
Lockwood, & Williams, 2004). For the latter interval, use
`ci_method = "monte_carlo"` in
[`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md)
at analysis. The search brackets the target mean width and refines the
bracket at integer sample sizes. Its result varies with the draws.

**Beyond the simple model.** The planning population assumes
standardized observed variables, one mediator, no covariates, and no
direct effect. With a nonzero direct effect the residual variance of
\\Y\\ is \\1 - b^2 - c'^2 - 2abc'\\ rather than \\1 - b^2\\, so assuming
\\c' = 0\\ errs toward a larger sample whenever \\c'(c' + 2ab) \> 0\\
(consistent mediation) and toward a smaller one otherwise. When the
direct effect, covariates, several mediators, or latent variables matter
to the design, plan by simulation from the full model with
[`ss_aipe_composite_sem`](https://yelleknek.github.io/DMAR/reference/ss_aipe_composite_sem.md),
labeling the paths and defining the indirect effect via `ab := a*b`; its
intervals are the Wald intervals of the fitted model, the same target as
the closed form here.
[`ss_aipe_indirect_effect_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_indirect_effect_sensitivity.md)
quantifies what a plan from this page delivers when the population paths
differ from the planning values.

## References

Fritz, M. S., & MacKinnon, D. P. (2007). Required sample size to detect
the mediated effect. *Psychological Science, 18*(3), 233–239.
[doi:10.1111/j.1467-9280.2007.01882.x](https://doi.org/10.1111/j.1467-9280.2007.01882.x)

Lachowicz, M. J., Preacher, K. J., & Kelley, K. (2018). A novel measure
of effect size for mediation analysis. *Psychological Methods, 23*(2),
244–261. [doi:10.1037/met0000165](https://doi.org/10.1037/met0000165)

MacKinnon, D. P., Lockwood, C. M., Hoffman, J. M., West, S. G., &
Sheets, V. (2002). A comparison of methods to test mediation and other
intervening variable effects. *Psychological Methods, 7*(1), 83–104.
[doi:10.1037/1082-989X.7.1.83](https://doi.org/10.1037/1082-989X.7.1.83)

MacKinnon, D. P., Lockwood, C. M., & Williams, J. (2004). Confidence
limits for the indirect effect: Distribution of the product and
resampling methods. *Multivariate Behavioral Research, 39*(1), 99–128.
[doi:10.1207/s15327906mbr3901_4](https://doi.org/10.1207/s15327906mbr3901_4)

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge.

Muthén, L. K., & Muthén, B. O. (2002). How to use a Monte Carlo study to
decide on sample size and determine power. *Structural Equation
Modeling, 9*(4), 599–620.
[doi:10.1207/S15328007SEM0904_8](https://doi.org/10.1207/S15328007SEM0904_8)

Preacher, K. J., & Kelley, K. (2011). Effect size measures for mediation
models: Quantitative strategies for communicating indirect effects.
*Psychological Methods, 16*(2), 93–115.
[doi:10.1037/a0022658](https://doi.org/10.1037/a0022658)

Schoemann, A. M., Boulton, A. J., & Short, S. D. (2017). Determining
power and sample size for simple and complex mediation models. *Social
Psychological and Personality Science, 8*(4), 379–386.
[doi:10.1177/1948550617715068](https://doi.org/10.1177/1948550617715068)

Sobel, M. E. (1982). Asymptotic confidence intervals for indirect
effects in structural equation models. *Sociological Methodology, 13*,
290–312.

Tofighi, D., & Kelley, K. (2020). Improved inference in mediation
analysis: Introducing the model-based constrained optimization
procedure. *Psychological Methods, 25*(4), 496–515.
[doi:10.1037/met0000259](https://doi.org/10.1037/met0000259)

Tofighi, D., & MacKinnon, D. P. (2011). RMediation: An R package for
mediation analysis confidence intervals. *Behavior Research Methods,
43*(3), 692–700.
[doi:10.3758/s13428-011-0076-x](https://doi.org/10.3758/s13428-011-0076-x)

## See also

[`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md)
for the analysis the plan feeds;
[`ss_aipe_composite_sem`](https://yelleknek.github.io/DMAR/reference/ss_aipe_composite_sem.md)
for AIPE planning of an indirect effect in an arbitrary lavaan model;
[`ss_aipe_indirect_effect_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_indirect_effect_sensitivity.md);
[`ss_aipe_partial_r`](https://yelleknek.github.io/DMAR/reference/ss_aipe_partial_r.md),
[`ss_aipe_semipartial_r`](https://yelleknek.github.io/DMAR/reference/ss_aipe_semipartial_r.md),
[`ss_aipe_rc`](https://yelleknek.github.io/DMAR/reference/ss_aipe_rc.md)

[`design_consequences`](https://yelleknek.github.io/DMAR/reference/design_consequences.md)
for what a chosen design delivers: power, the Type S (sign) and Type M
(exaggeration) errors of the significance filter, and the expected
confidence interval width.

Other AIPE sample size planning:
[`ss_aipe_c_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_c_sensitivity.md),
[`ss_aipe_cliff_delta()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cliff_delta.md),
[`ss_aipe_cliff_delta_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cliff_delta_sensitivity.md),
[`ss_aipe_composite_sem()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_composite_sem.md),
[`ss_aipe_crossed()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_crossed.md),
[`ss_aipe_crossed_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_crossed_sensitivity.md),
[`ss_aipe_cv_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cv_sensitivity.md),
[`ss_aipe_equivalence_r()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_r.md),
[`ss_aipe_equivalence_r_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_r_sensitivity.md),
[`ss_aipe_equivalence_smd()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_smd.md),
[`ss_aipe_equivalence_smd_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_smd_sensitivity.md),
[`ss_aipe_icc()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_icc.md),
[`ss_aipe_icc_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_icc_sensitivity.md),
[`ss_aipe_indirect_effect_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_indirect_effect_sensitivity.md),
[`ss_aipe_mean()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_mean.md),
[`ss_aipe_mean_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_mean_sensitivity.md),
[`ss_aipe_mixed_effects_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_mixed_effects_sensitivity.md),
[`ss_aipe_omega_squared()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_omega_squared.md),
[`ss_aipe_omega_squared_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_omega_squared_sensitivity.md),
[`ss_aipe_partial_r()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_partial_r.md),
[`ss_aipe_partial_r_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_partial_r_sensitivity.md),
[`ss_aipe_pcm_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_pcm_sensitivity.md),
[`ss_aipe_r()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_r.md),
[`ss_aipe_r_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_r_sensitivity.md),
[`ss_aipe_reliability_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reliability_sensitivity.md),
[`ss_aipe_rmsea_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_rmsea_sensitivity.md),
[`ss_aipe_semipartial_r()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_semipartial_r.md),
[`ss_aipe_semipartial_r_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_semipartial_r_sensitivity.md),
[`ss_aipe_two_phase()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_two_phase.md),
[`ss_aipe_two_phase_cost()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_two_phase_cost.md),
[`ss_aipe_two_phase_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_two_phase_sensitivity.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
ss_aipe_indirect_effect(0.40, 0.40, width = 0.20)
#>  term                     value ci_method
#>  necessary_N              116   wald     
#>  expected_width           0.200 wald     
#>  true_std_reg_coef_a      0.400 wald     
#>  true_std_reg_coef_b      0.400 wald     
#>  true_std_indirect_effect 0.160 wald     
#>  width                    0.200 wald     
#>  conf_level               0.950 wald     
#> 
#> Confidence level: 95%
# Plan for a product-quantile interval using reduced replication counts.
ss_aipe_indirect_effect(
  0.40, 0.40, width = 0.20, method = "simulation",
  ci_method = "monte_carlo", G = 100, D = 1000, seed = 113
)
#>  term                     value ci_method  
#>  necessary_N              125   monte_carlo
#>  expected_width           0.195 monte_carlo
#>  true_std_reg_coef_a      0.400 monte_carlo
#>  true_std_reg_coef_b      0.400 monte_carlo
#>  true_std_indirect_effect 0.160 monte_carlo
#>  width                    0.200 monte_carlo
#>  conf_level               0.950 monte_carlo
#> 
#> Confidence level: 95%
```
