# Confidence Interval for the Population Squared Multiple Correlation Coefficient

Constructs a confidence interval for the population squared multiple
correlation coefficient \\\rho^2\\ by inverting the sampling
distribution of the sample \\R^2\\. The confidence interval is for the
population value \\\rho^2\\; the required input is the corresponding
sample value, the observed sample squared multiple correlation
coefficient \\R^2\\ (or, equivalently, the observed *F*-statistic and
degrees of freedom). The right choice of sampling distribution, and so
the right interval, depends on whether the predictors are treated as
random draws from a joint multivariate normal distribution (the default
and the typical case in the behavioral, educational, and social
sciences) or as fixed by design (planned dosing levels, factorial
covariates, etc.). The function selects the sampling distribution via
`random_predictors` and inverts the corresponding noncentral
distribution; the construction is the regression analog of a noncentral
distribution based CI on a standardized effect size (Steiger & Fouladi,
1992; Kelley, 2007).

## Usage

``` r
ci_R2(
  R2 = NULL,
  df_1 = NULL,
  df_2 = NULL,
  conf_level = 0.95,
  random_predictors = TRUE,
  F_value = NULL,
  N = NULL,
  p = NULL,
  alpha_lower = NULL,
  alpha_upper = NULL,
  tol = 1e-09
)
```

## Arguments

- R2:

  Observed value of the sample squared multiple correlation coefficient

- df_1:

  Numerator degrees of freedom

- df_2:

  Denominator degrees of freedom

- conf_level:

  Nominal confidence level (default `0.95`). A numeric level must be
  greater than 0 and less than 1.

- random_predictors:

  Whether or not the predictor variables are random or fixed (random is
  default)

- F_value:

  Obtained *F*-value

- N:

  Sample size

- p:

  Number of predictors

- alpha_lower:

  Type I error for the lower confidence limit

- alpha_upper:

  Type I error for the upper confidence limit. The table records
  `1 - alpha_lower - alpha_upper` as the nominal level. When the two
  tail areas differ, it also records both areas, which the line beneath
  the printed table,
  [`results_sentence`](https://yelleknek.github.io/DMAR/reference/dmar_output_helpers.md),
  and the `alpha_lower` and `alpha_upper` columns of `tidy()` state;
  with a tail area of 0 the interval is a one-sided confidence bound.

- tol:

  The convergence tolerance passed to
  [`uniroot`](https://rdrr.io/r/stats/uniroot.html) when
  `random_predictors = FALSE` and the confidence limits are found by
  inverting the noncentral *F* distribution (see
  [`ci_nc_F`](https://yelleknek.github.io/DMAR/reference/ci_nc_F.md));
  ignored when `random_predictors = TRUE`, where each limit is found to
  about 12 significant digits (see Details). The search can extend to
  the limit at 1.

## Value

With fixed predictors, `endpoint_diagnostics` distinguishes inverted
endpoints, a lower limit clamped to zero, a one-sided open limit, and an
unavailable upper limit (see
[`ci_pvaf`](https://yelleknek.github.io/DMAR/reference/ci_pvaf.md)). A
3-row `data.frame` with columns `term`, `value`, `prob_less`, and
`prob_greater`. The rows are ordered `"ci_lower"` (lower confidence
limit on the population \\\rho^2\\), `"R2"` (the sample squared multiple
correlation coefficient supplied by the user, the point estimate), and
`"ci_upper"` (upper confidence limit on the population \\\rho^2\\), so
the point estimate sits between its confidence limits. The `prob_less`
and `prob_greater` columns are `NA` on the `"R2"` row. With fixed
predictors (`random_predictors = FALSE`) they hold, on the row of each
limit, the two tail areas at the observed *F* of the noncentral *F*
distribution whose noncentrality parameter corresponds to that limit:
`prob_less` is the area at or above the observed *F* and `prob_greater`
the area at or below it (the reverse of the columns of the same names in
[`ci_nc_F`](https://yelleknek.github.io/DMAR/reference/ci_nc_F.md)), so
`prob_less` is `alpha_lower` on the `"ci_lower"` row and `prob_greater`
is `alpha_upper` on the `"ci_upper"` row. With a tail area of 0 no limit
is computed on that side (the lower limit is 0, or the upper limit is
1), and the row of that limit holds the requested area, 0, and its
complement, 1. When `alpha_lower` is larger than 0 and the observed *F*
is below the `alpha_lower` critical value, so that the lower limit is 0,
the `"ci_lower"` row holds the tail areas of the central *F*
distribution, whose area at or above the observed *F* is the *p*-value
of the *F*-test and is larger than `alpha_lower`; those areas describe
the central distribution and not the coverage of the interval. Both
columns are `NA` on the `"ci_upper"` row when the upper limit is
undefined. With random predictors (`random_predictors = TRUE`) the
columns hold the requested tail areas in the same arrangement,
`alpha_lower` and its complement on the `"ci_lower"` row and the
complement of `alpha_upper` and `alpha_upper` on the `"ci_upper"` row,
whatever the limits are, except when the upper limit is undefined.

With random predictors (`random_predictors = TRUE`) each limit is found
by Newton's method on the exact distribution of the sample \\R^2\\, to
about 12 significant digits; with fixed predictors the limits are found
by inversion of the noncentral *F* distribution.

**An undefined upper limit.** The upper limit is the population value at
which the probability of a sample \\R^2\\ at or below the observed one
falls to `alpha_upper`. That probability is largest at \\\rho^2 = 0\\,
so when the observed \\R^2\\ is at or below the `alpha_upper` quantile
of its distribution at \\\rho^2 = 0\\, no population value is consistent
with the sample at that level, and no upper limit exists. The
`"ci_upper"` row is then `NA` in its value and in both tail columns, the
lower limit is 0, and a warning of class `dmar_result_qualified` says
why; this holds for random and for fixed predictors alike. With a 95
percent interval it happens in 2.5 percent of samples when \\\rho^2 =
0\\ and less often for a larger \\\rho^2\\; for example, \\R^2 = .003\\
with \\N = 50\\ and \\p = 3\\ is below the .025 quantile, .0046.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

In a nearly perfect regression the two limits can differ from one by
less than one part per million; with random predictors the distribution
is then evaluated from its characteristic function (see below). For a
fixed design, very large noncentralities may exceed the Poisson
summation limit of
[`ci_nc_F`](https://yelleknek.github.io/DMAR/reference/ci_nc_F.md). The
calculation then stops with a numerical condition. For example, this
occurs at a sample R-squared of .99999999 with five predictors and 50
cases.

**Fixed vs.\\ random predictors.** The two regression models give
*different* sampling distributions for the sample \\R^2\\, and so
different confidence intervals. Under fixed predictors the design matrix
is treated as constant in hypothetical replications of the study, and
the omnibus \\F\\-statistic \\F = (R^2 / p) / ((1 - R^2) / (N - p -
1))\\ follows a noncentral *F* with \\p\\ and \\N - p - 1\\ degrees of
freedom and noncentrality \\\lambda = N \rho^2 / (1 - \rho^2)\\ (Cohen,
1988); the CI is obtained by inverting that distribution at the supplied
confidence level (see
[`ci_nc_F`](https://yelleknek.github.io/DMAR/reference/ci_nc_F.md)).
Under random predictors the design matrix is itself a draw from a joint
multivariate normal distribution and the unconditional sampling
distribution of the sample \\R^2\\ is due to Fisher (1928). `ci_R2`
inverts that exact distribution, which it evaluates as a negative
binomial mixture of beta distributions (Gurland, 1968, p. 280, Equations
38 and 39) or, for a population value near 1 or a very large \\N\\, by
numerical inversion of its characteristic function (Gurland, 1968,
Theorem 1; Gil-Pelaez, 1951). This improves upon the three-moment
noncentral *F* approximation of Lee (1971, Section 5.1), which Algina
and Olejnik (2000) inverted by bisection: with 1 to 8 predictors and 90
to 99 percent confidence, the approximate limits differ from the exact
ones by up to about .06 with 10 cases and by less than .001 with 50 or
more. Gatsonis and Sampson (1989) document the comparison of random and
fixed predictors and show that treating random predictors as fixed tends
to over-state precision (and so under-state the CI width); the
discrepancy is modest at moderate to large \\N\\ but non-trivial at
small \\N\\ with moderate-to-large effects. In the behavioral,
educational, and social sciences predictor variables are almost always
random, so the default is `random_predictors = TRUE`; pass
`random_predictors = FALSE` for designs in which the predictor variables
are fixed by design.

## References

Algina, J. & Olejnik, S. (2000). Determining sample size for accurate
estimation of the squared multiple correlation coefficient.
*Multivariate Behavioral Research, 35*, 119–137.
[doi:10.1207/s15327906mbr3501_5](https://doi.org/10.1207/s15327906mbr3501_5)

Cohen, J. (1988). *Statistical power analysis for the behavioral
sciences* (2nd ed.). Hillsdale, NJ: Lawrence Erlbaum.

Fisher, R. A. (1928). The general sampling distribution of the multiple
correlation coefficient. *Proceedings of the Royal Society of London,
Series A, 121*(788), 654–673.
[doi:10.1098/rspa.1928.0224](https://doi.org/10.1098/rspa.1928.0224)

Gatsonis, C., & Sampson, A. R. (1989). Multiple correlation: Exact power
and sample size calculations. *Psychological Bulletin, 106*(3), 516–524.

Gil-Pelaez, J. (1951). Note on the inversion theorem. *Biometrika,
38*(3–4), 481–482.
[doi:10.1093/biomet/38.3-4.481](https://doi.org/10.1093/biomet/38.3-4.481)

Gurland, J. (1968). A relatively simple form of the distribution of the
multiple correlation coefficient. *Journal of the Royal Statistical
Society, Series B, 30*(2), 276–283.
[doi:10.1111/j.2517-6161.1968.tb00726.x](https://doi.org/10.1111/j.2517-6161.1968.tb00726.x)

Kelley, K. (2007). Confidence intervals for standardized effect sizes:
Theory, application, and implementation. *Journal of Statistical
Software, 20*(8), 1–24.
[doi:10.18637/jss.v020.i08](https://doi.org/10.18637/jss.v020.i08)

Kelley, K. (2008). Sample size planning for the squared multiple
correlation coefficient: Accuracy in parameter estimation via narrow
confidence intervals. *Multivariate Behavioral Research, 43*, 524–555.
[doi:10.1080/00273170802490632](https://doi.org/10.1080/00273170802490632)

Lee, Y.-S. (1971). Some results on the sampling distribution of the
multiple correlation coefficient. *Journal of the Royal Statistical
Society, Series B, 33*(1), 117–130.
[doi:10.1111/j.2517-6161.1971.tb00863.x](https://doi.org/10.1111/j.2517-6161.1971.tb00863.x)

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge. (See Chapter 3 on \\R^2\\ as a model comparison effect
size.)

Smithson, M. (2003). *Confidence intervals*. Thousand Oaks, CA: Sage
Publications.

Steiger, J. H., & Fouladi, R. T. (1992). R2: A computer program for
interval estimation, power calculations, sample size estimation, and
hypothesis testing in multiple regression. *Behavior Research Methods,
Instruments, & Computers, 24*(4), 581–582.
[doi:10.3758/BF03203611](https://doi.org/10.3758/BF03203611)

## See also

[`ss_aipe_R2`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2.md),
[`ci_nc_F`](https://yelleknek.github.io/DMAR/reference/ci_nc_F.md), and
[`ci_sem_R2`](https://yelleknek.github.io/DMAR/reference/ci_sem_R2.md)
for a latent outcome in a fitted SEM.

Other confidence intervals for effect sizes:
[`ci_c()`](https://yelleknek.github.io/DMAR/reference/ci_c.md),
[`ci_c_ancova()`](https://yelleknek.github.io/DMAR/reference/ci_c_ancova.md),
[`ci_c_ancova_bp()`](https://yelleknek.github.io/DMAR/reference/ci_c_ancova_bp.md),
[`ci_correlation`](https://yelleknek.github.io/DMAR/reference/ci_correlation.md),
[`ci_cv()`](https://yelleknek.github.io/DMAR/reference/ci_cv.md),
[`ci_eta_squared()`](https://yelleknek.github.io/DMAR/reference/ci_eta_squared.md),
[`ci_eta_squared_generalized()`](https://yelleknek.github.io/DMAR/reference/ci_eta_squared_generalized.md),
[`ci_mahalanobis()`](https://yelleknek.github.io/DMAR/reference/ci_mahalanobis.md),
[`ci_omega_squared()`](https://yelleknek.github.io/DMAR/reference/ci_omega_squared.md),
[`ci_pvaf()`](https://yelleknek.github.io/DMAR/reference/ci_pvaf.md),
[`ci_ratio_of_means()`](https://yelleknek.github.io/DMAR/reference/ci_ratio_of_means.md),
[`ci_ratio_of_means_paired()`](https://yelleknek.github.io/DMAR/reference/ci_ratio_of_means_paired.md),
[`ci_rc()`](https://yelleknek.github.io/DMAR/reference/ci_rc.md),
[`ci_reg_coef()`](https://yelleknek.github.io/DMAR/reference/ci_reg_coef.md),
[`ci_rmsea()`](https://yelleknek.github.io/DMAR/reference/ci_rmsea.md),
[`ci_sc()`](https://yelleknek.github.io/DMAR/reference/ci_sc.md),
[`ci_sc_ancova()`](https://yelleknek.github.io/DMAR/reference/ci_sc_ancova.md),
[`ci_sm()`](https://yelleknek.github.io/DMAR/reference/ci_sm.md),
[`ci_smd()`](https://yelleknek.github.io/DMAR/reference/ci_smd.md),
[`ci_smd_c()`](https://yelleknek.github.io/DMAR/reference/ci_smd_c.md),
[`ci_snr()`](https://yelleknek.github.io/DMAR/reference/ci_snr.md),
[`ci_src()`](https://yelleknek.github.io/DMAR/reference/ci_src.md),
[`ci_srsnr()`](https://yelleknek.github.io/DMAR/reference/ci_srsnr.md),
[`contrast_adjusted()`](https://yelleknek.github.io/DMAR/reference/contrast_adjusted.md),
[`plot_smd()`](https://yelleknek.github.io/DMAR/reference/plot_smd.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# For random predictor variables.
ci_R2(R2 = 0.25, N = 100, p = 5, conf_level = 0.95, random_predictors = TRUE)
#>  term     value prob_less prob_greater
#>  ci_lower 0.080 0.025     0.975       
#>  R2       0.250 <NA>      <NA>        
#>  ci_upper 0.372 0.975     0.025       
#> 
#> Confidence level: 95%

ci_R2(
  F_value = 6.266667, N = 100, p = 5, conf_level = 0.95,
  random_predictors = TRUE
)
#>  term     value prob_less prob_greater
#>  ci_lower 0.080 0.025     0.975       
#>  R2       0.250 <NA>      <NA>        
#>  ci_upper 0.372 0.975     0.025       
#> 
#> Confidence level: 95%

# For fixed predictor variables.
ci_R2(
  R2 = 0.25, N = 100, p = 5, conf_level = 0.95, random_predictors =
    FALSE
)
#>  term     value prob_less prob_greater
#>  ci_lower 0.081 0.025     0.975       
#>  R2       0.250 <NA>      <NA>        
#>  ci_upper 0.354 0.975     0.025       
#> 
#> Confidence level: 95%

ci_R2(
  F_value = 6.266667, N = 100, p = 5, conf_level = 0.95,
  random_predictors = FALSE
)
#>  term     value prob_less prob_greater
#>  ci_lower 0.081 0.025     0.975       
#>  R2       0.250 <NA>      <NA>        
#>  ci_upper 0.354 0.975     0.025       
#> 
#> Confidence level: 95%

# One sided confidence intervals when predictors are random.
ci_R2(
  R2 = 0.25, N = 100, p = 5, alpha_lower = 0.05, alpha_upper = 0,
  conf_level = NULL, random_predictors = TRUE
)
#>  term     value prob_less prob_greater
#>  ci_lower 0.099 0.050     0.950       
#>  R2       0.250 <NA>      <NA>        
#>  ci_upper 1.000 1.000     0.000       
#> 
#> Confidence level: 95% (one-sided: the lower limit is the 95% lower confidence bound, with tail area 0.05 below it and none above the upper limit)

ci_R2(
  R2 = 0.25, N = 100, p = 5, alpha_lower = 0, alpha_upper = 0.05,
  conf_level = NULL, random_predictors = TRUE
)
#>  term     value prob_less prob_greater
#>  ci_lower 0.000 0.000     1.000       
#>  R2       0.250 <NA>      <NA>        
#>  ci_upper 0.347 0.950     0.050       
#> 
#> Confidence level: 95% (one-sided: the upper limit is the 95% upper confidence bound, with tail area 0.05 above it and none below the lower limit)

# One sided confidence intervals when predictors are fixed.
ci_R2(
  R2 = 0.25, N = 100, p = 5, alpha_lower = 0.05, alpha_upper = 0,
  conf_level = NULL, random_predictors = FALSE
)
#>  term     value prob_less prob_greater
#>  ci_lower 0.100 0.050     0.950       
#>  R2       0.250 <NA>      <NA>        
#>  ci_upper 1.000 1.000     0.000       
#> 
#> Confidence level: 95% (one-sided: the lower limit is the 95% lower confidence bound, with tail area 0.05 below it and none above the upper limit)

ci_R2(
  R2 = 0.25, N = 100, p = 5, alpha_lower = 0, alpha_upper = 0.05,
  conf_level = NULL, random_predictors = FALSE
)
#>  term     value prob_less prob_greater
#>  ci_lower 0.000 0.000     1.000       
#>  R2       0.250 <NA>      <NA>        
#>  ci_upper 0.332 0.950     0.050       
#> 
#> Confidence level: 95% (one-sided: the upper limit is the 95% upper confidence bound, with tail area 0.05 above it and none below the lower limit)
```
