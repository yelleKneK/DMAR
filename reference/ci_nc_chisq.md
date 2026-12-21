# Confidence Interval for the Noncentrality Parameter of a Noncentral Chi Square Distribution

Finds the noncentrality parameters of a noncentral chi square
distribution that bracket an observed chi square value with the
requested tail probabilities, giving a confidence interval on the
population noncentrality parameter. Together with
[`ci_nc_t`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md) and
[`ci_nc_F`](https://yelleknek.github.io/DMAR/reference/ci_nc_F.md), this
is one of the low-level noncentral distribution workhorses on which the
`ci_*` confidence interval functions are built; most analyses reach it
through those functions rather than calling it directly. The function
corresponds to `conf.limits.nc.chisq()` in MBESS; its name places it in
the `ci_*` family because a confidence interval is what it computes.

## Usage

``` r
ci_nc_chisq(
  chisq = NULL,
  conf_level = 0.95,
  df = NULL,
  alpha_lower = NULL,
  alpha_upper = NULL,
  tol = 1e-09,
  verbose = TRUE,
  ...
)
```

## Arguments

- chisq:

  The observed chi square value

- conf_level:

  Nominal confidence level (default `0.95`) for a symmetric interval. A
  numeric level must be greater than 0 and less than 1.

- df:

  The degrees of freedom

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
  when the observed `chisq` is so small that even at \\\lambda = 0\\ the
  lower-tail probability is already below `alpha_upper`, so the upper
  limit is undefined (a warning is issued).

- prob_less:

  (`verbose = TRUE`) The probability \\P(X \le \mathtt{chisq})\\ that an
  observation from the noncentral chi square distribution centered at
  the row's limit falls at or below the observed `chisq`.

- prob_greater:

  (`verbose = TRUE`) The complementary probability \\P(X \ge
  \mathtt{chisq})\\. For a positive finite lower limit this equals
  `alpha_lower` on the `ci_lower` row. At a zero limit both
  probabilities are those of the central distribution. At a positive
  finite upper limit it equals \\1 - \mathtt{alpha\\upper}\\ on the
  `ci_upper` row.

## Details

Each confidence limit is the noncentrality parameter \\\lambda \ge 0\\
of a noncentral chi square distribution with `df` degrees of freedom
whose appropriate tail at the observed `chisq` contains the requested
probability:

- the lower limit satisfies \\P(X \ge \mathtt{chisq}) =
  \mathtt{alpha\\lower}\\;

- the upper limit satisfies \\P(X \le \mathtt{chisq}) =
  \mathtt{alpha\\upper}\\.

The two conditions run in opposite directions in \\\lambda\\: the
lower-tail probability \\P(X \le \mathtt{chisq})\\ is continuous and
strictly decreasing in the noncentrality parameter, so the upper-tail
probability \\P(X \ge \mathtt{chisq})\\ is continuous and strictly
increasing in it. The lower limit is the \\\lambda\\ at which the upper
tail has grown to `alpha_lower`, and the upper limit is the \\\lambda\\
at which the lower tail has shrunk to `alpha_upper`. Each is therefore
the unique non-negative root of a one-dimensional equation. The root
search compares log probabilities in the requested tail and widens its
bracket as needed. For tail areas below 0.0001 it sums the
central-distribution mixture, with an omitted Poisson mass of at most
twice the requested tail area times \\10^{-14}\\. A search that would
require more than 250001 mixture terms stops with a
`dmar_computation_failed` condition.

Because the noncentrality parameter is bounded below by zero, the lower
limit is set to zero whenever the observed `chisq` is smaller than the
`alpha_lower` critical value of the central chi square distribution
(i.e., the data is consistent with \\\lambda = 0\\ at the requested
confidence level). A warning is issued in that case, and the achieved
probabilities reported in the output reflect the actual values at
\\\lambda = 0\\.

Symmetrically, when the observed `chisq` is so small that even at
\\\lambda = 0\\ the lower-tail probability is already below
`alpha_upper`, no \\\lambda \ge 0\\ places as much as `alpha_upper` mass
at or below `chisq`; the upper limit is undefined and is returned as
`NA`, with a warning.

For a tail area of at least 0.0001 and a noncentrality above \\10^5\\,
the distribution function is summed directly as the Poisson mixture of
central chi square distributions it is, \\P(X \le x) = \sum_j
\pi_j(\lambda/2) P(\chi^2\_{df + 2j} \le x)\\, where \\\pi_j(\mu)\\ is
the Poisson probability of \\j\\ with mean \\\mu\\, over the terms that
carry all but \\10^{-17}\\ of the Poisson mass in each tail. R's
[`pchisq()`](https://rdrr.io/r/stats/Chisquare.html) loses accuracy
above about \\10^5\\, as its help page warns, and above about \\2 \times
10^6\\ its series stops before it reaches the bulk of the Poisson
weights, which once collapsed both limits to a single value below the
statistic. For these ordinary tail areas at noncentralities up to
\\10^5\\, the calculation uses
[`pchisq()`](https://rdrr.io/r/stats/Chisquare.html).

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

[`ci_nc_t`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md),
[`ci_nc_F`](https://yelleknek.github.io/DMAR/reference/ci_nc_F.md),
[`stats::pchisq()`](https://rdrr.io/r/stats/Chisquare.html),
[`stats::qchisq()`](https://rdrr.io/r/stats/Chisquare.html),
[`uniroot`](https://rdrr.io/r/stats/uniroot.html)

Other noncentral distribution confidence intervals:
[`ci_nc_F()`](https://yelleknek.github.io/DMAR/reference/ci_nc_F.md),
[`ci_nc_t()`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# A typical call to the function.
ci_nc_chisq(chisq = 30, conf_level = 0.95, df = 15)
#>  term     value  prob_less prob_greater
#>  ci_lower 1.407  0.975     0.025       
#>  ci_upper 38.877 0.025     0.975       
#> 
#> Confidence level: 95%

# A one-sided (upper) confidence interval.
ci_nc_chisq(
  chisq = 30, alpha_lower = 0, alpha_upper = 0.05,
  conf_level = NULL, df = 15
)
#>  term     value  prob_less prob_greater
#>  ci_lower 0.000  0.988     0.012       
#>  ci_upper 34.628 0.050     0.950       
#> 
#> Confidence level: 95% (one-sided: the upper limit is the 95% upper confidence bound, with tail area 0.05 above it and none below the lower limit)
```
