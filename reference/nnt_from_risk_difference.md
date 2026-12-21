# Number Needed to Treat From a Risk Difference and Its Interval

Transform a risk difference and, optionally, its interval to the signed
reciprocal scale. Positive values indicate more events in group 1;
whether those events are beneficial is determined by the outcome
definition.

## Usage

``` r
nnt_from_risk_difference(difference, ci_lower = NULL, ci_upper = NULL)
```

## Arguments

- difference:

  A risk difference in \[-1, 1\].

- ci_lower, ci_upper:

  Optional risk-difference confidence limits supplied together in
  ascending order.

## Value

A fitted table with a signed `nnt` estimate, and one row per connected
part of the confidence set, with columns `ci_lower` and `ci_upper`. At
zero difference the point estimate is infinite. An interval spanning
zero produces two disjoint unbounded intervals. Without input limits,
output limits are missing.

## References

Altman, D. G. (1998). Confidence intervals for the number needed to
treat. *BMJ, 317*, 1309–1312.
[doi:10.1136/bmj.317.7168.1309](https://doi.org/10.1136/bmj.317.7168.1309)

## Examples

``` r
nnt_from_risk_difference(0.10, -0.05, 0.25)
#>  nnt    ci_lower ci_upper
#>  10.000 -Inf     -20.000 
#>  10.000 4.000    Inf     
```
