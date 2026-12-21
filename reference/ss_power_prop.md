# Sample Size for a Test of Two Independent Proportions

Plan equal-sized independent groups using the normal approximation of
[`stats::power.prop.test()`](https://rdrr.io/r/stats/power.prop.test.html).
The null test pools the two proportions and the alternative uses the two
separate binomial variances. No continuity correction is applied.

## Usage

``` r
ss_power_prop(
  p_1,
  p_2,
  desired_power = 0.8,
  alpha_level = 0.05,
  alternative = c("two_sided", "one_sided"),
  strict = FALSE
)
```

## Arguments

- p_1, p_2:

  Planning event probabilities in groups 1 and 2.

- desired_power:

  Desired probability of rejecting the null.

- alpha_level:

  Significance level.

- alternative:

  A two-sided test, or a one-sided test in the direction of the
  specified difference.

- strict:

  For a two-sided test, include rejection in the opposite tail in its
  power. The default follows
  [`stats::power.prop.test`](https://rdrr.io/r/stats/power.prop.test.html).

## Value

A fitted table reporting the integer sample size per group, total sample
size, and attained power at that size.

## Details

For nondegenerate probabilities the equality null also corresponds to a
risk ratio or odds ratio of one.
[`power_fisher_exact`](https://yelleknek.github.io/DMAR/reference/power_fisher_exact.md)
evaluates power for Fisher's conditional test at a specified design.

## Examples

``` r
ss_power_prop(0.25, 0.40)
#>  term                  value
#>  necessary_n_per_group 152  
#>  total_N               304  
#>  actual_power          0.800
#>  p_1                   0.250
#>  p_2                   0.400
#>  alpha_level           0.050
#>  desired_power         0.800
```
