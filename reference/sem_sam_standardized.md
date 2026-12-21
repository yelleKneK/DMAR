# Standardized Local SAM Regression Coefficients

Estimates the standardized slopes for a latent outcome regressed on one
or two latent predictors. The optional case bootstrap estimates both the
measurement and structural models again and recomputes the standardizing
variances on every draw. The example requires the suggested package
lavaan.

## Usage

``` r
sem_sam_standardized(
  data,
  factors,
  outcome,
  ci_method = c("none", "percentile"),
  B = 1000L,
  conf_level = 0.95,
  seed = NULL,
  progress = NULL
)
```

## Arguments

- data:

  Data frame of independent cases with continuous numeric items. Other
  columns have no bearing on the sample.

- factors:

  Named list of at least two disjoint sets of at least three item names.
  Factor and item names must be distinct, syntactic R names. The first
  item in each set fixes its factor's positive orientation.

- outcome:

  Name of the outcome factor in `factors`. The other one or two factors
  are its predictors and may be correlated.

- ci_method:

  Use `"none"` for estimates or `"percentile"` for pointwise
  case-bootstrap intervals.

- B:

  Number of attempted bootstrap resamples. Default 1000.

- conf_level:

  Nominal confidence level. Default 0.95.

- seed:

  Optional whole-number seed. A supplied seed preserves the caller's
  random number stream.

- progress:

  Optional callback accepting attempted and requested counts. Returning
  `FALSE` raises `dmar_bootstrap_cancelled`.

## Value

A table with outcome, predictor, fully standardized estimate and
optional confidence limits. Attributes `bootstrap` and `draws` record
attempts, usable fits, failures with reasons and the standardized
estimates for each attempted draw.

## Details

The procedure uses local ML SAM and complete, independent, continuous
observations with disjoint first-order blocks. Fully standardized
coefficients use the total variance of each construct. The same sampled
rows enter every block and the structural fit. Only proper, converged
draws contribute to intervals.

In a simulation with three indicators per factor, two predictors and 400
cases, nominal 95 normal observations and 92.3 data sets per design, 399
draws). The reported rate varied by design. Percentile intervals for
latent R-squared exclude zero even when its population value is zero.
This function reports slopes.

## See also

[`sem_sam`](https://yelleknek.github.io/DMAR/reference/sem_sam.md),
[`sem_sam_correlations`](https://yelleknek.github.io/DMAR/reference/sem_sam_correlations.md)

## Examples

``` r
blocks <- list(v = paste0("x", 1:3), t = paste0("x", 4:6),
               s = paste0("x", 7:9))
sem_sam_standardized(lavaan::HolzingerSwineford1939, blocks, "s")
#>  outcome predictor estimate ci_lower ci_upper
#>  s       v         0.349    <NA>     <NA>    
#>  s       t         0.113    <NA>     <NA>    
```
