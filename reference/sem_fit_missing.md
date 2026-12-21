# Complete-Data RMSEA From Incomplete Continuous Observations

Estimates the population normal-theory RMSEA of a covariance model from
the first-stage saturated mean and covariance estimates under ignorably
missing observations. Uses the plug-in bias correction and discrepancy
interval of Lai (2021). The example requires the suggested package
lavaan.

## Usage

``` r
sem_fit_missing(fit, conf_level = 0.9)
```

## Arguments

- fit:

  A single-group continuous FIML fit with raw independent cases, no
  auxiliary or conditional variables, and freely estimated intercepts
  for all observed variables. Covariance models with no imposed equality
  or inequality constraints are supported.

- conf_level:

  Confidence level, default 0.90.

## Value

A one-row table with RMSEA, its Wald limits on the discrepancy scale
transformed to RMSEA, the uncorrected discrepancy, its estimated bias
and standard error, and informative and complete case counts.

## Details

Requires multivariate normal observations and an ignorable MCAR or MAR
mechanism. The first-stage covariance uncertainty comes from the
observed information at the unrestricted FIML solution. The second stage
minimizes the complete-data normal discrepancy. Sampling error can give
a negative corrected discrepancy, which is set to zero before the
interval is formed, as in the author's code. In a 12-indicator N = 300
design with population RMSEA .05, 90 intervals covered .95 under the
published MAR condition and .96 for MCAR (100 datasets per cell). These
intervals averaged .065 wide.

## References

Lai, K. (2021). Correct estimation methods for RMSEA under missing data.
*Structural Equation Modeling, 28*, 207–218.
[doi:10.1080/10705511.2020.1755864](https://doi.org/10.1080/10705511.2020.1755864)

## See also

[`sem_fit_measures`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md)

## Examples

``` r
d <- lavaan::HolzingerSwineford1939[paste0("x", 1:6)]
d$x5[seq(4, nrow(d), by = 5)] <- NA_real_
fit <- lavaan::cfa("a =~ x1+x2+x3; b =~ x4+x5+x6", d, missing = "fiml")
sem_fit_missing(fit)
#>  N   complete_cases df discrepancy bias  discrepancy_se rmsea rmsea_ci_lower
#>  301 241            8  0.111       0.027 0.041          0.102 0.046         
#>  rmsea_ci_upper
#>  0.137         
#> 
#> Confidence level: 90%
```
