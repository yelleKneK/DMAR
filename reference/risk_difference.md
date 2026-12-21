# Risk Difference, Risk Ratio and Odds Ratio for Two Independent Groups

Estimate the difference or ratio of two event probabilities, or the
ratio of their odds. Group 1 is compared with group 2. The observed
sample proportions are used for each point estimate.

## Usage

``` r
risk_difference(
  counts = NULL,
  successes = NULL,
  n_per_group = NULL,
  conf_level = 0.95
)

risk_ratio(
  counts = NULL,
  successes = NULL,
  n_per_group = NULL,
  conf_level = 0.95
)

odds_ratio(
  counts = NULL,
  successes = NULL,
  n_per_group = NULL,
  conf_level = 0.95
)
```

## Arguments

- counts:

  A two-by-two frequency table. Rows are groups 1 and 2, columns are
  events and non-events, in that order.

- successes, n_per_group:

  Alternatively, two event counts and two positive group sizes, supplied
  in group order.

- conf_level:

  Nominal confidence level.

## Value

A fitted
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
holding the lower limit, point estimate, upper limit, and event count
and size of each group. A ratio unidentified by the sample has estimate
`NA`.

## Details

The risk difference is \\p_1-p_2\\, with Newcombe's method 10 combining
the independent groups' Wilson score limits. The risk ratio is
\\p_1/p_2\\, with limits from inversion of Koopman's asymptotic score
test. The nuisance event probability is estimated under each proposed
ratio. The odds ratio is the cross-product ratio, with a central
conditional exact confidence interval computed by
[`stats::fisher.test()`](https://rdrr.io/r/stats/fisher.test.html).

These methods need independent observations. Use
[`ci_proportion_paired`](https://yelleknek.github.io/DMAR/reference/ci_proportion_paired.md)
for a paired design. A zero event count in one group can produce a zero
or infinite ratio. If neither group has an event, the risk ratio is
undefined and its confidence set is \\\[0,\infty)\\. The same applies to
the odds ratio if the event is constant over both groups. No cell
correction is applied.

## References

Newcombe, R. G. (1998). Interval estimation for the difference between
independent proportions: Comparison of eleven methods. *Statistics in
Medicine, 17*, 873–890.

Koopman, P. A. R. (1984). Confidence intervals for the ratio of two
binomial proportions. *Biometrics, 40*, 513–517.

Fagerland, M. W., Lydersen, S., & Laake, P. (2015). Recommended
confidence intervals for two independent binomial proportions.
*Statistical Methods in Medical Research, 24*, 224–254.
[doi:10.1177/0962280211415469](https://doi.org/10.1177/0962280211415469)

## Examples

``` r
groups <- rbind(c(12, 48), c(22, 38))
risk_difference(groups)
#>  term            value 
#>  ci_lower        -0.317
#>  risk_difference -0.167
#>  ci_upper        -0.005
#>  successes_1     12    
#>  n_1             60    
#>  successes_2     22    
#>  n_2             60    
#> 
#> Confidence level: 95%
risk_ratio(groups)
#>  term        value
#>  ci_lower    0.297
#>  risk_ratio  0.545
#>  ci_upper    0.981
#>  successes_1 12   
#>  n_1         60   
#>  successes_2 22   
#>  n_2         60   
#> 
#> Confidence level: 95%
odds_ratio(groups)
#>  term        value
#>  ci_lower    0.172
#>  odds_ratio  0.432
#>  ci_upper    1.054
#>  successes_1 12   
#>  n_1         60   
#>  successes_2 22   
#>  n_2         60   
#> 
#> Confidence level: 95%
```
