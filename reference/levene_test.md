# Levene and Brown–Forsythe Tests of Homogeneity of Spread

Compare the mean absolute deviations about a group-specific median
(Brown–Forsythe) or mean (Levene) across independent groups.

## Usage

``` r
levene_test(
  x,
  group = NULL,
  data = NULL,
  center = c("median", "mean"),
  na_action = stats::na.omit
)
```

## Arguments

- x:

  Numeric observations or a two-sided formula with a single group, such
  as `response ~ group`.

- group:

  Group membership for vector input, one value per observation.

- data:

  Data frame used to evaluate a formula.

- center:

  Group center. The default is `"median"`.

- na_action:

  Missing-data action applied jointly to response and group. The default
  omits incomplete pairs. Use
  [`stats::na.fail`](https://rdrr.io/r/stats/na.fail.html) to refuse
  them.

## Value

A one-row fitted table with the F statistic, degrees of freedom,
approximate p-value, number of groups, number of observations and
center.

## Details

The statistic is the between-group mean square divided by the
within-group mean square of the absolute deviations. Its approximate F
reference uses the number of groups minus one and the total number of
observations minus the number of groups as degrees of freedom. Under a
common distributional shape, differences in the mean absolute deviations
reflect differences in scale. When shapes differ, equal variances alone
need not imply equal mean absolute deviations. A group needs at least
two observations. If all deviations are constant within groups, the F
statistic is infinite when their group means differ and undefined when
the group means agree.

## References

Brown, M. B., & Forsythe, A. B. (1974). Robust tests for the equality of
variances. *Journal of the American Statistical Association, 69*,
364–367.
[doi:10.1080/01621459.1974.10482955](https://doi.org/10.1080/01621459.1974.10482955)

## See also

[`obrien_test`](https://yelleknek.github.io/DMAR/reference/obrien_test.md)

## Examples

``` r
levene_test(weight ~ group, data = PlantGrowth)
#>  statistic df_1 df_2 p_value N  n_groups center
#>  1.119     2    27   0.3412  30 3        median
levene_test(PlantGrowth$weight, PlantGrowth$group, center = "mean")
#>  statistic df_1 df_2 p_value N  n_groups center
#>  1.237     2    27   0.3062  30 3        mean  
```
