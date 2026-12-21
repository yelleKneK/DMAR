# Paired Difference Between the Areas Under Two ROC Curves

Compare two scoring rules applied to the same people. DeLong's empirical
covariance accounts for the dependence between the two ROC areas.

## Usage

``` r
auc_difference(score_1, score_2, event, conf_level = 0.95)
```

## Arguments

- score_1, score_2:

  Numeric vectors of scores in the same case order. For both scores
  larger means more evidence for the event. Reverse the sign of an
  oppositely oriented score before the call.

- event:

  Logical vector identifying the event and control groups.

- conf_level:

  Nominal confidence level. Default 0.95.

## Value

One row giving group sizes, omitted count, both empirical areas, the
first minus the second area, its standard error, limits and p-value.

## Details

People must be independent. The calculation uses common complete cases
across the outcome and both scores. Each case-control tie counts one
half. The variance is the sample variance of within-case placement
differences divided by the number of cases plus its control analogue.
The two-sided Wald limits use the standard normal reference and are
intersected with the attainable range. Very small groups can give poor
coverage. When the empirical variance is zero, the point estimate is
retained and the limits and p-value are missing.

## References

DeLong, E. R., DeLong, D. M., & Clarke-Pearson, D. L. (1988). Comparing
the areas under two or more correlated receiver operating characteristic
curves: A nonparametric approach. *Biometrics, 44*, 837–845.
[doi:10.2307/2531595](https://doi.org/10.2307/2531595)

## See also

[`auc_by_cluster`](https://yelleknek.github.io/DMAR/reference/auc_by_cluster.md),
[`vargha_delaney_A`](https://yelleknek.github.io/DMAR/reference/vargha_delaney_A.md)

## Examples

``` r
auc_difference(
  c(1, 2, 5, 6, 3, 4), c(1, 4, 2, 6, 3, 5),
  c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE)
)
#>  n_cases n_controls n_missing auc_1 auc_2 difference se    ci_lower ci_upper
#>  3       3          0         0.778 0.889 -0.111     0.314 -0.727   0.505   
#>  p_value
#>  0.7237 
#> 
#> Confidence level: 95%
```
