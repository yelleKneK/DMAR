# Standardized Mean Difference

Estimates the standardized mean difference (Cohen's *d*), the difference
between two group means divided by the pooled standard deviation, from
either raw data or summary statistics. Expressing the difference in
standard deviation units frees the comparison from the raw measurement
units, so effects can be compared across measures and studies; either
the ordinary or the unbiased (Hedges, 1981) estimate can be returned.

## Usage

``` r
smd(
  group_1 = NULL,
  group_2 = NULL,
  mean_1 = NULL,
  mean_2 = NULL,
  s_1 = NULL,
  s_2 = NULL,
  s = NULL,
  n_1 = NULL,
  n_2 = NULL,
  unbiased = FALSE
)
```

## Arguments

- group_1:

  Raw data for group 1

- group_2:

  Raw data for group 2

- mean_1:

  The mean of group 1

- mean_2:

  The mean of group 2

- s_1:

  The standard deviation of group 1 (i.e., the square root of the
  unbiased estimator of the population variance)

- s_2:

  The standard deviation of group 2 (i.e., the square root of the
  unbiased estimator of the population variance)

- s:

  The pooled group standard deviation (i.e., the square root of the
  unbiased estimator of the population variance)

- n_1:

  The sample size within group 1

- n_2:

  The sample size within group 2

- unbiased:

  Returns the unbiased estimate of the standardized mean difference

## Value

A 1-row `data.frame` with columns `term` (`"smd"`) and `value` (the
estimated standardized mean difference). The pooled standard deviation
the mean difference was divided by is the attribute `pooled_sd`:
computed from the groups or from `s_1`, `s_2`, `n_1`, and `n_2`, or `s`
itself when `s` is given. Its square is the pooled variance.

At extreme input scales the calculation changes units by powers of two.
A nonzero result outside the floating-point range raises
`dmar_numeric_range`.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

When `unbiased=TRUE`, the unbiased estimate of the standardized mean
difference is returned (Hedges, 1981). The correction multiplies the
estimate by \\J(\nu) = \Gamma(\nu/2) / \\\sqrt{\nu/2}\\\Gamma((\nu -
1)/2)\\\\ with \\\nu = n_1 + n_2 - 2\\ degrees of freedom. \\J(1) = 0\\:
on 1 degree of freedom the mean of the estimate does not exist, so no
multiple of it is unbiased, and the corrected value would be 0 whatever
the data. A call with `unbiased = TRUE` and \\n_1 + n_2 = 3\\ (possible
only from summary statistics) is therefore refused, with a condition of
class `dmar_hedges_correction_undefined` (see
[`dmar_metadata`](https://yelleknek.github.io/DMAR/reference/dmar_metadata.md)).
With \\n_1 + n_2 = 2\\ there are no degrees of freedom, \\J(0)\\ is not
defined, and the call is refused with the same class.

From summary statistics with `s_1` and `s_2`, each of `n_1` and `n_2`
must be at least 2, because a group of one observation has no standard
deviation; a smaller value is refused with a condition of class
`dmar_argument_invalid`, as raw data with a group of one are refused.

## References

Cohen, J. (1988). *Statistical power analysis for the behavioral
sciences* (2nd ed.). Hillsdale, NJ: Lawrence Erlbaum.

Cumming, G., & Finch, S. (2001). A primer on the understanding, use, and
calculation of confidence intervals that are based on central and
noncentral distributions. *Educational and Psychological Measurement,
61*(4), 532–574.
[doi:10.1177/0013164401614002](https://doi.org/10.1177/0013164401614002)

Hedges, L. V. (1981). Distribution theory for Glass's Estimator of
effect size and related estimators. *Journal of Educational Statistics,
6*(2), 107–128.

Kelley, K. (2005) The effects of nonnormal distributions on confidence
intervals around the standardized mean difference: Bootstrap and
parametric confidence intervals, *Educational and Psychological
Measurement, 65*, 51–69.
[doi:10.1177/0013164404264850](https://doi.org/10.1177/0013164404264850)

Kelley, K. (2007). Confidence intervals for standardized effect sizes:
Theory, application, and implementation. *Journal of Statistical
Software, 20*(8), 1–24.
[doi:10.18637/jss.v020.i08](https://doi.org/10.18637/jss.v020.i08)

Kelley, K., & Rausch, J. R. (2006). Sample size planning for the
standardized mean difference: Accuracy in parameter estimation via
narrow confidence intervals. *Psychological Methods, 11*(4), 363–385.
[doi:10.1037/1082-989X.11.4.363](https://doi.org/10.1037/1082-989X.11.4.363)

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge. (See Chapter 4 on individual comparisons and Chapter 3
on one-way ANOVA.)

Steiger, J. H., & Fouladi, R. T. (1997). Noncentrality interval
estimation and the evaluation of statistical models. In L. L. Harlow, S.
A. Mulaik, & J. H. Steiger (Eds.), *What if there were no significance
tests?* (pp. 221–257). Mahwah, NJ: Lawrence Erlbaum.

## See also

[`smd_c`](https://yelleknek.github.io/DMAR/reference/smd_c.md),
[`ci_smd`](https://yelleknek.github.io/DMAR/reference/ci_smd.md),
[`ci_smd_c`](https://yelleknek.github.io/DMAR/reference/ci_smd_c.md),
[`ss_aipe_smd`](https://yelleknek.github.io/DMAR/reference/ss_aipe_smd.md),
[`ss_power_smd`](https://yelleknek.github.io/DMAR/reference/ss_power_smd.md),
[`plot_smd`](https://yelleknek.github.io/DMAR/reference/plot_smd.md),
[`ci_nc_t`](https://yelleknek.github.io/DMAR/reference/ci_nc_t.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# Generate sample data.
set.seed(113)
g.1 <- rnorm(n = 25, mean = 0.5, sd = 1)
g.2 <- rnorm(n = 25, mean = 0, sd = 1)
smd(group_1 = g.1, group_2 = g.2)
#>  term value
#>  smd  0.399

M.x <- 0.66745
M.y <- 0.24878
sd <- 1.048
smd(mean_1 = M.x, mean_2 = M.y, s = sd)
#>  term value
#>  smd  0.399

M.x <- 0.66745
M.y <- 0.24878
n1 <- 25
n2 <- 25
sd.1 <- 0.95817
sd.2 <- 1.1311
smd(mean_1 = M.x, mean_2 = M.y, s_1 = sd.1, s_2 = sd.2, n_1 = n1, n_2 = n2)
#>  term value
#>  smd  0.399

smd(
  mean_1 = M.x, mean_2 = M.y, s_1 = sd.1, s_2 = sd.2, n_1 = n1, n_2 = n2,
  unbiased = TRUE
)
#>  term value
#>  smd  0.393
```
