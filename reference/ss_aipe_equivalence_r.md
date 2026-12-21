# AIPE Sample Size Planning for an Equivalence Test on the Pearson Correlation

Computes the minimum sample size needed so that the equivalence CI (the
CI on the Pearson correlation \\\rho\\ at confidence level `conf_level`)
has expected full width \\\le \omega\\ (Kelley, 2007; Lakens, 2017),
where \\\rho\\ is `true_cor` and \\\omega\\ is `width`. The interval
decides the two one-sided tests at level \\\alpha\\ = (1 - `conf_level`)
/ 2, so the default 90% CI is the interval of tests at .05. The interval
is the Fisher's \\Z\\ construction that
[`equivalence_r`](https://yelleknek.github.io/DMAR/reference/equivalence_r.md)
and
[`ci_r`](https://yelleknek.github.io/DMAR/reference/ci_correlation.md)
use, so the plan and the analysis invert the same interval.

## Usage

``` r
ss_aipe_equivalence_r(
  true_cor = 0,
  width,
  conf_level = 0.9,
  assurance = NULL,
  seed = NULL
)
```

## Arguments

- true_cor:

  Population correlation \\\rho\\ the sample size is planned for. The
  planner treats this value as the truth;
  [`ss_aipe_equivalence_r_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_r_sensitivity.md)
  shows what the plan delivers when the truth (`true_cor` there) differs
  from the value planned with (`supposed_cor` there). Default `0`: the
  confidence interval for a correlation is widest at \\\rho = 0\\, so
  the default plans under the widest-interval case and is conservative
  for any other value.

- width:

  Target full CI width on the correlation scale (e.g., `0.20` for a 90%
  CI of width 0.20). Must be in \\(0, 2)\\, the width of the correlation
  scale itself.

- conf_level:

  Confidence level of the interval planned for, a single number strictly
  between 0 and 1. The interval decides the two one-sided tests at level
  \\\alpha\\ = (1 - `conf_level`) / 2, which is `alpha_level` in
  [`equivalence_r`](https://yelleknek.github.io/DMAR/reference/equivalence_r.md).
  Default `0.90`, the interval of tests at .05.

- assurance:

  Optional assurance probability in \\(0, 1)\\. When supplied, the
  function chooses *N* so that the probability of achieving `width` or
  less is at least `assurance` (Kelley, Maxwell, & Rausch, 2003).
  Default `NULL` (no assurance correction).

- seed:

  `NULL` (the default) to draw from the current random number stream, or
  a single number that makes the call reproducible; a supplied seed is
  set for this call only, and the caller's random number state is
  restored when the function returns.

## Value

A 4-row `data.frame` with columns `term` and `value`: the recommended
sample size `necessary_N`, the target `width`, the planning value
`true_cor`, and the resulting `expected_width` at the chosen *N*. The
`conf_level` attribute records the confidence level of the interval.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

**Closed form on the Fisher's \\Z\\ scale.** The equivalence CI has
half-width \\h = z\_{1-\alpha} / \sqrt{N - 3}\\ on the Fisher's \\Z\\
scale, and its width on the correlation scale is \$\$w(N) \\=\\
\tanh(Z\_\rho + h) - \tanh(Z\_\rho - h),\$\$ where \\Z\_\rho =
\tanh^{-1}(\rho)\\. The function returns the smallest integer \\N \ge
4\\ with \\w(N) \le \omega\\. At \\\rho = 0\\ this is available in
closed form, \\N = \lceil 3 + (z\_{1-\alpha} / \tanh^{-1}(\omega / 2))^2
\rceil, \\ and away from zero the back-transform shortens the interval,
so the required *N* can only decrease as \\\|\rho\|\\ grows.

**Choosing the width from equivalence bounds.** To leave room for an
equivalence verdict inside bounds \\(-b, b)\\, the interval must at
minimum fit inside the bounds when centered at the anticipated \\\rho\\,
so a width somewhat below \\2 b\\ (for \\\rho\\ near 0) is the natural
target; the Monte Carlo sensitivity sibling
[`ss_aipe_equivalence_r_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_r_sensitivity.md)
reports the realized proportion of equivalence verdicts at the planned
*N*.

**Assurance.** Under `assurance = q`, the function increments \\N\\
until the Monte Carlo probability that the realized width is \\\le
\omega\\ is at least \\q\\, drawing the sampling distribution of
\\\widehat Z\\ as normal with mean \\Z\_\rho\\ and variance \\1 / (N -
3)\\.

## References

Counsell, A., & Cribbie, R. A. (2015). Equivalence tests for comparing
correlation and regression coefficients. *British Journal of
Mathematical and Statistical Psychology, 68*(2), 292–309.
[doi:10.1111/bmsp.12045](https://doi.org/10.1111/bmsp.12045)

Goertzen, J. R., & Cribbie, R. A. (2010). Detecting a lack of
association: An equivalence testing approach. *British Journal of
Mathematical and Statistical Psychology, 63*(3), 527–537.
[doi:10.1348/000711009X475853](https://doi.org/10.1348/000711009X475853)

Kelley, K. (2007). Confidence intervals for standardized effect sizes:
Theory, application, and implementation. *Journal of Statistical
Software, 20*(8), 1–24.
[doi:10.18637/jss.v020.i08](https://doi.org/10.18637/jss.v020.i08)

Kelley, K., Maxwell, S. E., & Rausch, J. R. (2003). Obtaining power or
obtaining precision: Delineating methods of sample-size planning.
*Evaluation & the Health Professions, 26*(3), 258–287.
[doi:10.1177/0163278703255242](https://doi.org/10.1177/0163278703255242)

Lakens, D. (2017). Equivalence tests: A practical primer for *t* tests,
correlations, and meta-analyses. *Social Psychological and Personality
Science, 8*(4), 355–362.
[doi:10.1177/1948550617697177](https://doi.org/10.1177/1948550617697177)

Schuirmann, D. J. (1987). A comparison of the two one-sided tests
procedure and the power approach for assessing the equivalence of
average bioavailability. *Journal of Pharmacokinetics and
Biopharmaceutics, 15*(6), 657–680.

## See also

[`equivalence_r`](https://yelleknek.github.io/DMAR/reference/equivalence_r.md),
[`ss_aipe_r`](https://yelleknek.github.io/DMAR/reference/ss_aipe_r.md),
[`ci_r`](https://yelleknek.github.io/DMAR/reference/ci_correlation.md),
[`ss_aipe_equivalence_smd`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_smd.md),
[`ss_aipe_equivalence_r_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_r_sensitivity.md)

Other AIPE sample size planning:
[`ss_aipe_c_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_c_sensitivity.md),
[`ss_aipe_cliff_delta()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cliff_delta.md),
[`ss_aipe_cliff_delta_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cliff_delta_sensitivity.md),
[`ss_aipe_composite_sem()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_composite_sem.md),
[`ss_aipe_crossed()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_crossed.md),
[`ss_aipe_crossed_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_crossed_sensitivity.md),
[`ss_aipe_cv_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cv_sensitivity.md),
[`ss_aipe_equivalence_r_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_r_sensitivity.md),
[`ss_aipe_equivalence_smd()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_smd.md),
[`ss_aipe_equivalence_smd_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_smd_sensitivity.md),
[`ss_aipe_icc()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_icc.md),
[`ss_aipe_icc_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_icc_sensitivity.md),
[`ss_aipe_indirect_effect()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_indirect_effect.md),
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
# 1. Plan for a 90% CI on the correlation of width <= 0.20, under
#    the widest-interval planning value true_cor = 0:
ss_aipe_equivalence_r(true_cor = 0, width = 0.20)
#>  term           value
#>  necessary_N    272  
#>  width          0.200
#>  true_cor       0    
#>  expected_width 0.200
#> 
#> Confidence level: 90%

# 2. The same width assuming a true correlation of 0.30 requires
#    fewer participants, since the interval narrows away from zero:
ss_aipe_equivalence_r(true_cor = 0.30, width = 0.20)
#>  term           value
#>  necessary_N    226  
#>  width          0.200
#>  true_cor       0.300
#>  expected_width 0.200
#> 
#> Confidence level: 90%

# 3. With 80% assurance (the assurance path is Monte Carlo, so give a
#    seed for a reproducible result):
ss_aipe_equivalence_r(
  true_cor = 0.30, width = 0.20, assurance = 0.80,
  seed = 113
)
#>  term           value
#>  necessary_N    240  
#>  width          0.200
#>  true_cor       0.300
#>  expected_width 0.194
#> 
#> Confidence level: 90%
```
