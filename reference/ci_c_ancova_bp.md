# Bryant–Paulson Simultaneous Confidence Intervals for Contrasts of Adjusted Means in ANCOVA

Constructs Tukey–Kramer-type *simultaneous* confidence intervals on one
or more contrasts of covariate-adjusted means in the analysis of
covariance (ANCOVA) when the covariate(s) are *random*, using the
Bryant–Paulson generalized studentized range (see
[`bryant_paulson`](https://yelleknek.github.io/DMAR/reference/bryant_paulson.md)).
Unlike the per-comparison interval of
[`ci_c_ancova`](https://yelleknek.github.io/DMAR/reference/ci_c_ancova.md),
these intervals control the *familywise* error rate over the whole
family of comparisons and, through the Bryant–Paulson critical value,
correctly account for the extra sampling uncertainty that comes from
estimating the covariate adjustment from random covariates. Naively
applying Tukey's method to adjusted means ignores that uncertainty and
produces intervals that are too narrow (below-nominal coverage). The
Bryant–Paulson critical value exceeds the studentized range critical
value for the same \\\alpha\\, number of means, and error degrees of
freedom, so these intervals are wider than Tukey's (Maxwell, Delaney, &
Kelley, 2027, Chapter 9). Over the range of Bryant and Paulson's (1976)
Table 1, the excess is under 5% for every number of means and both
tabled \\\alpha\\ levels (.05 and .01) when the error degrees of freedom
\\\nu\\ are at least 14 with one covariate, 30 with two, or 40 with
three. It grows as \\\nu\\ falls and as the numbers of covariates and
means rise; at \\\nu = 2\\ and \\\alpha = .05\\ it reaches 34% with one
covariate and 84% with three (92% at \\\alpha = .01\\).

## Usage

``` r
ci_c_ancova_bp(
  adj_means,
  s_ancova,
  c_weights = NULL,
  n_per_group,
  n_covariates = 1L,
  df = NULL,
  conf_level = 0.95,
  contrast_type = c("pairwise", "allowance"),
  se_method = c("bryant_paulson", "MDK"),
  cov_means = NULL,
  SS_within_X = NULL
)
```

## Arguments

- adj_means:

  A numeric vector of the covariate-adjusted group means (one per
  group). The number of groups \\k\\ is inferred from its length.

- s_ancova:

  The standard deviation of the errors from the ANCOVA model, i.e., the
  square root of the ANCOVA error mean square (use the standard
  deviation, *not* the variance from the source table).

- c_weights:

  Optional contrast weights. May be (i) a numeric vector of length \\k\\
  giving a single contrast, or (ii) a matrix/data.frame with \\k\\
  columns, each row a contrast. If `NULL` (the default), all
  \\k(k-1)/2\\ pairwise comparisons are returned. For each contrast the
  weights should sum to zero.

- n_per_group:

  Either a single number giving the common per-group sample size or a
  numeric vector of per-group sample sizes. The Bryant–Paulson
  distribution is exact for balanced designs; for unequal \\n\\ a
  Tukey–Kramer harmonic adjustment is used (see Details).

- n_covariates:

  The number of random covariates, \\p\\. Default `1`.

- df:

  Optional error degrees of freedom \\\nu\\. If `NULL` (default) it is
  computed for a one-way ANCOVA as \\\nu = \sum n - k - p\\. Supply it
  directly for other designs (e.g., a randomized-block ANCOVA, where
  \\\nu\\ differs).

- conf_level:

  Nominal simultaneous (familywise) confidence level. Default `0.95`. A
  numeric level must be greater than 0 and less than 1.

- contrast_type:

  One of `"pairwise"` (default) or `"allowance"`. `"pairwise"` uses the
  Tukey–Kramer quadratic standard error, exact for pairwise comparisons.
  `"allowance"` uses Tukey's allowance, which yields intervals that hold
  simultaneously over *all* contrasts, including complex ones (this is
  the form in Eq. (2.4) of Bryant and Bruvold, 1980). The width factor
  each choice applies is given in Details. The two coincide for pairwise
  comparisons.

- se_method:

  Standard error paired with the Bryant–Paulson range critical value.
  The default `"bryant_paulson"` uses their design constant. `"MDK"`
  stands for Maxwell, Delaney, and Kelley (2027): for a pairwise
  comparison and one covariate, it adds the observed covariate
  separation, as in their Equations 9.37 and 9.41. It generally gives a
  wider interval, with a different coverage justification.

- cov_means, SS_within_X:

  With `se_method = "MDK"`, covariate means in group order and the
  pooled within-group covariate sum of squares.

## Value

A `data.frame` (class
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md))
with one row per contrast and columns `contrast` (a label), `estimate`
(the contrast of adjusted means \\\hat\psi\\), `ci_lower`, and
`ci_upper`. The Bryant–Paulson critical value used is stored in the
`"critical_value"` attribute and the confidence level in the
`"conf_level"` attribute (printed beneath the table).

In the fitted table, the character `result_id` column identifies the
fitted result for each row.

## Details

Studentized-range quantiles obtained by numerical integration require
both tail areas to exceed `1e-13`, the mass truncated by the quadrature.
The ordinary two-group range has a closed form and needs no such cutoff.

**The interval.** For a contrast \\\psi = \sum_i c_i \theta_i\\ of
adjusted means, the simultaneous interval is \$\$\hat\psi \\\pm\\
q\_{\alpha;\\p,k,\nu}\\ \hat\sigma\_{y\mid x}\\ w(c),\$\$ where
\\q\_{\alpha;\\p,k,\nu}\\ is the upper-\\\alpha\\ Bryant–Paulson
critical value
([`qbryant_paulson`](https://yelleknek.github.io/DMAR/reference/bryant_paulson.md))
and the width factor is \\w(c) = \tfrac{1}{\sqrt2}\sqrt{\sum_i
c_i^2/n_i}\\ for `contrast_type = "pairwise"` or \\w(c) = \tfrac12
\sum_i \|c_i\| \sqrt{1/n}\\ for `contrast_type = "allowance"` (balanced
\\n\\). For a pairwise difference with common \\n\\ both reduce to
\\q\_{\alpha;\\p,k,\nu}\\\hat\sigma\_{y\mid x}\sqrt{1/n}\\, reproducing
the critical difference of Bryant and Bruvold (1980).

**Standard error in the default procedure.** By design the standard
error here does *not* include the \\(\bar X_i - \bar X_j)^2 /
SS\_{\mathrm{within}(X)}\\ term that appears in a single-comparison
ANCOVA interval
([`ci_c_ancova`](https://yelleknek.github.io/DMAR/reference/ci_c_ancova.md)).
Bryant and Paulson (1976, Equations 7 and 8) define their range
statistic with the design constants of the analysis of variance alone in
its denominator, and their critical values are the quantiles of that
statistic; the random-covariate uncertainty is carried by the (larger)
critical value, which holds *on average* over the covariate
distribution. Maxwell, Delaney, and Kelley (2027, Chapter 9, Equations
9.37 and 9.41) instead pair the Bryant–Paulson critical value with the
per-comparison standard error, which includes the term
(`se_method = "MDK"`); that interval is wider by the factor \\\\1 +
(\bar X_i - \bar X_j)^2 / \[SS\_{\mathrm{within}(X)} \sum_i
c_i^2/n_i\]\\^{1/2}\\ for a pairwise comparison, which is close to 1
when the groups' covariate means are close (in the book's Chapter 9
depression example the half-widths differ by less than 0.2 percent,
about .01). The default holds its familywise level when the groups have
equal population means on the covariate, as under random assignment.
When those means differ, as they can for naturally occurring groups, its
coverage is lower. At a nominal level of .95 with three groups, it is
about .94 when the means are 0, 0.5, and 1 within-group standard
deviations and about .89 when they are 0, 1, and 2, with 5 to 100 cases
per group. In the same conditions `"MDK"` stays at or slightly above
.95.

**Unequal sample sizes.** For unbalanced designs the `"pairwise"`
standard error uses \\\sqrt{c_i^2/n_i}\\ directly (the Tukey–Kramer
generalization); coverage is then approximate but typically very close
to nominal and slightly conservative.

## References

Bryant, J. L., & Paulson, A. S. (1976). An extension of Tukey's method
of multiple comparisons to experimental designs with random concomitant
variables. *Biometrika, 63*, 631–638.

Bryant, J. L., & Bruvold, N. T. (1980). Multiple comparison procedures
in the analysis of covariance. *Journal of the American Statistical
Association, 75*(372), 874–880.
[doi:10.2307/2287175](https://doi.org/10.2307/2287175)

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge. (See Chapter 9.)

## See also

[`bryant_paulson`](https://yelleknek.github.io/DMAR/reference/bryant_paulson.md)
for the underlying distribution;
[`ci_c_ancova`](https://yelleknek.github.io/DMAR/reference/ci_c_ancova.md)
for the per-comparison interval;
[`ancova`](https://yelleknek.github.io/DMAR/reference/ancova.md) for an
ANCOVA fit.

Other confidence intervals for effect sizes:
[`ci_R2()`](https://yelleknek.github.io/DMAR/reference/ci_R2.md),
[`ci_c()`](https://yelleknek.github.io/DMAR/reference/ci_c.md),
[`ci_c_ancova()`](https://yelleknek.github.io/DMAR/reference/ci_c_ancova.md),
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
# Bryant and Bruvold (1980) worked example: 6 panels, 1 covariate, nu = 14,
# ANCOVA error MS = 0.01326. Here the design is a randomized block with
# s = 4 blocks, so the per-group size for the adjusted-mean SE is 4 and the
# error df (14) must be supplied directly. The multiplier for these
# intervals is a Bryant--Paulson quantile, which has no closed form; it is
# obtained by inverting the distribution function with a root search.
adj <- c(3.595, 3.619, 4.102, 4.515, 4.618, 4.876)
bp <- ci_c_ancova_bp(
  adj_means = adj, s_ancova = sqrt(0.01326),
  n_per_group = 4, n_covariates = 1, df = 14
)
bp
#>  contrast          estimate ci_lower ci_upper
#>  group_1 - group_2 -0.024   -0.302   0.254   
#>  group_1 - group_3 -0.507   -0.785   -0.229  
#>  group_1 - group_4 -0.920   -1.198   -0.642  
#>  group_1 - group_5 -1.023   -1.301   -0.745  
#>  group_1 - group_6 -1.281   -1.559   -1.003  
#>  group_2 - group_3 -0.483   -0.761   -0.205  
#>  group_2 - group_4 -0.896   -1.174   -0.618  
#>  group_2 - group_5 -0.999   -1.277   -0.721  
#>  group_2 - group_6 -1.257   -1.535   -0.979  
#>  group_3 - group_4 -0.413   -0.691   -0.135  
#>  group_3 - group_5 -0.516   -0.794   -0.238  
#>  group_3 - group_6 -0.774   -1.052   -0.496  
#>  group_4 - group_5 -0.103   -0.381   0.175   
#>  group_4 - group_6 -0.361   -0.639   -0.083  
#>  group_5 - group_6 -0.258   -0.536   0.020   
#> 
#> Confidence level: 95%
# The multiplier is 4.83 and every pairwise critical difference is 0.278,
# matching the paper; the 15 intervals hold jointly at the 95 percent level.
# The multiplier is kept on the result, so the critical difference can be
# rebuilt by hand as q * s_ancova * sqrt(1/n):
attr(bp, "critical_value")
#> [1] 4.829856
attr(bp, "critical_value")*sqrt(0.01326)*sqrt(1/4)
#> [1] 0.278084

# A complex contrast (say panels 1 and 2 against panels 3 through 6) is
# requested by passing its weights to c_weights, together with
# contrast_type = "allowance", the all-contrasts form of Eq. (2.4) of
# Bryant and Bruvold. That contrast of adjusted means is -0.921, with
# simultaneous limits of -1.199 and -0.643.
ci_c_ancova_bp(
  adj_means = adj, s_ancova = sqrt(0.01326),
  c_weights = c(0.5, 0.5, -0.25, -0.25, -0.25, -0.25),
  n_per_group = 4, n_covariates = 1, df = 14,
  contrast_type = "allowance"
)
#>  contrast   estimate ci_lower ci_upper
#>  contrast_1 -0.921   -1.199   -0.643  
#> 
#> Confidence level: 95%
```
