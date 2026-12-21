# Confidence Interval for the Noncentrality Parameter of a Noncentral *F* Distribution

Finds the noncentrality parameters of a noncentral *F*-distribution that
bracket an observed *F*-value with the requested tail probabilities,
giving a confidence interval on the population noncentrality parameter.
Together with
[`ci_nc_t`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md) and
[`ci_nc_chisq`](https://yelleknek.github.io/DMAR/reference/ci_nc_chisq.md),
this is one of the low-level noncentral distribution workhorses on which
the `ci_*` confidence interval functions (e.g.,
[`ci_pvaf`](https://yelleknek.github.io/DMAR/reference/ci_pvaf.md),
[`ci_snr`](https://yelleknek.github.io/DMAR/reference/ci_snr.md),
[`ci_R2`](https://yelleknek.github.io/DMAR/reference/ci_R2.md)) are
built; most analyses reach it through those functions rather than
calling it directly. The function corresponds to `conf.limits.ncf()` in
MBESS; its name places it in the `ci_*` family because a confidence
interval is what it computes.

## Usage

``` r
ci_nc_F(
  F_value = NULL,
  conf_level = 0.95,
  df_1 = NULL,
  df_2 = NULL,
  alpha_lower = NULL,
  alpha_upper = NULL,
  tol = 1e-09,
  verbose = TRUE,
  ...
)
```

## Arguments

- F_value:

  The observed *F*-value

- conf_level:

  Nominal confidence level (default `0.95`) for a symmetric interval. A
  numeric level must be greater than 0 and less than 1.

- df_1:

  The numerator degrees of freedom

- df_2:

  The denominator degrees of freedom

- alpha_lower:

  The proportion of values beyond the lower limit (cannot be used with
  `conf_level`)

- alpha_upper:

  The proportion of values beyond the upper limit (cannot be used with
  `conf_level`)

- tol:

  A finite positive convergence tolerance passed to
  [`uniroot`](https://rdrr.io/r/stats/uniroot.html)

- verbose:

  Logical. The default, `TRUE`, returns and prints the tail
  probabilities alongside the values. Use `FALSE` to omit those
  probabilities from the returned table.

- ...:

  Additional arguments forwarded to
  [`uniroot`](https://rdrr.io/r/stats/uniroot.html)

## Value

A clamped lower bound signals the additional warning class
`dmar_nc_lower_boundary`. An unavailable upper bound signals
`dmar_nc_upper_unavailable`. The existing distribution-specific warning
classes also apply. A fitted
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
with one row per confidence limit and no point estimate. The nominal
`conf_level` and requested `alpha_lower` and `alpha_upper` are numeric
columns. The `result_id` identifies the calculation. For a tail
specification whose sub-unit level rounds to one in double precision,
`conf_level` is `NA_real_` and the two tail areas give the nominal level
exactly as one minus their sum. The `noncentral_reference` attribute
records the distribution, observed statistic and degrees of freedom.
`tidy()` retains both limit rows. `glance()` places their endpoints side
by side. The scientific columns are:

- term:

  Either `"ci_lower"` or `"ci_upper"`.

- value:

  The noncentrality parameter at that limit. `0` when `alpha_lower = 0`
  or the lower limit is unattainable; `Inf` when `alpha_upper = 0`; `NA`
  on the `ci_upper` row when the observed `F_value` is so small that
  even at \\\lambda = 0\\ the lower-tail probability is already below
  `alpha_upper`, leaving the upper noncentrality limit undefined (a
  warning is issued).

- prob_less:

  (`verbose = TRUE`) The probability \\P(F \le \mathtt{F\\value})\\ that
  an *F*-statistic from the noncentral *F*-distribution centered at the
  row's limit falls at or below the observed `F_value`.

- prob_greater:

  (`verbose = TRUE`) The complementary probability \\P(F \ge
  \mathtt{F\\value})\\. For a positive finite lower limit this equals
  `alpha_lower` on the `ci_lower` row. At a zero limit both
  probabilities are those of the central distribution. At a positive
  finite upper limit it equals \\1 - \mathtt{alpha\\upper}\\ on the
  `ci_upper` row.

## Details

Each confidence limit is the noncentrality parameter \\\lambda \ge 0\\
of a noncentral *F*-distribution with `df_1` and `df_2` degrees of
freedom whose appropriate tail at the observed `F_value` contains the
requested probability:

- the lower limit satisfies \\P(F \ge \mathtt{F\\value}) =
  \mathtt{alpha\\lower}\\;

- the upper limit satisfies \\P(F \le \mathtt{F\\value}) =
  \mathtt{alpha\\upper}\\.

The two conditions run in opposite directions in \\\lambda\\: the
lower-tail probability \\P(F \le \mathtt{F\\value})\\ is continuous and
strictly decreasing in the noncentrality parameter, so the upper-tail
probability \\P(F \ge \mathtt{F\\value})\\ is continuous and strictly
increasing in it. The lower limit is the \\\lambda\\ at which the upper
tail has grown to `alpha_lower`, and the upper limit is the \\\lambda\\
at which the lower tail has shrunk to `alpha_upper`. Each is therefore
the unique non-negative root of a one-dimensional equation. The root
search compares log probabilities in the requested tail and widens its
bracket as needed. For tail areas below 0.0001 or noncentrality above
100000 it sums the Poisson mixture of central beta probabilities, with
an omitted Poisson mass of at most twice the requested tail area times
\\10^{-14}\\. A search that would require more than 250001 mixture terms
stops with a `dmar_computation_failed` condition.

Because the noncentrality parameter is bounded below by zero, the lower
limit is set to zero whenever the observed `F_value` is smaller than the
`alpha_lower` critical value of the central *F*-distribution (i.e., the
data is consistent with \\\lambda = 0\\ at the requested confidence
level). A warning is issued in that case, and the achieved probabilities
reported in the output reflect the actual values at \\\lambda = 0\\
rather than the requested `alpha_lower`. The warning carries the
condition class `dmar_nc_F_clamp`, so a caller that inverts the
noncentral *F* repeatedly can muffle or deduplicate it by class.

## References

Cumming, G., & Finch, S. (2001). A primer on the understanding, use, and
calculation of confidence intervals that are based on central and
noncentral distributions. *Educational and Psychological Measurement,
61*(4), 532–574.
[doi:10.1177/0013164401614002](https://doi.org/10.1177/0013164401614002)

Kelley, K. (2007). Confidence intervals for standardized effect sizes:
Theory, application, and implementation. *Journal of Statistical
Software, 20*(8), 1–24.
[doi:10.18637/jss.v020.i08](https://doi.org/10.18637/jss.v020.i08)

## See also

[`ss_aipe_R2`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2.md),
[`ci_R2`](https://yelleknek.github.io/DMAR/reference/ci_R2.md),
[`ci_nc_t`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md),
[`ci_nc_chisq`](https://yelleknek.github.io/DMAR/reference/ci_nc_chisq.md),
[`stats::pf()`](https://rdrr.io/r/stats/Fdist.html),
[`stats::qf()`](https://rdrr.io/r/stats/Fdist.html),
[`uniroot`](https://rdrr.io/r/stats/uniroot.html)

Other noncentral distribution confidence intervals:
[`ci_nc_chisq()`](https://yelleknek.github.io/DMAR/reference/ci_nc_chisq.md),
[`ci_nc_t()`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
ci_nc_F(F_value = 5, conf_level = 0.95, df_1 = 5, df_2 = 100)
#>  term     value  prob_less prob_greater
#>  ci_lower 5.354  0.975     0.025       
#>  ci_upper 45.276 0.025     0.975       
#> 
#> Confidence level: 95%

# A one-sided (upper) confidence interval.
ci_nc_F(
  F_value = 5, conf_level = NULL, df_1 = 5, df_2 = 100,
  alpha_lower = 0, alpha_upper = 0.05
)
#>  term     value  prob_less prob_greater
#>  ci_lower 0.000  1.000     0.000       
#>  ci_upper 40.747 0.050     0.950       
#> 
#> Confidence level: 95% (one-sided: the upper limit is the 95% upper confidence bound, with tail area 0.05 above it and none below the lower limit)
```
