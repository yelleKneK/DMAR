# Two-Stage Fit of the Structural Model Among Latent Variables

Fits the hypothesized paths to the latent covariance estimates from a
simultaneous measurement model. Propagates first-stage uncertainty with
the V2/V5 correction of Zhang and Wu or the discrepancy curvature and
delta-method standard errors of Lai. The example requires the suggested
package lavaan.

## Usage

``` r
sem_fit_structural(
  measurement,
  structure,
  covariance = c("normal", "sandwich"),
  conf_level = 0.9,
  intervals = FALSE,
  method = c("zhang_wu", "lai")
)
```

## Arguments

- measurement:

  A first-stage, complete, single-group Wishart ML CFA with marker
  identification, freely estimated latent covariance matrix, and raw
  continuous data. All latent variables enter the structural model.

- structure:

  A lavaan path model for those latent variables. Include the variances
  of all exogenous variables.

- covariance:

  Use `"normal"` for the expected information or `"sandwich"` for a
  score-based first-stage covariance.

- conf_level:

  Pointwise interval confidence level, default 0.90.

- intervals:

  Logical. Request approximate pointwise intervals explicitly. The
  default returns estimates without intervals.

- method:

  Use `"zhang_wu"` for V2/V5 or `"lai"` for the discrepancy-curvature
  RMSEA and CFI estimator of Lai (2024).

## Value

A table of point estimates with optional pointwise intervals. Zhang and
Wu report corrected chi-square, RMSEA, CFI and SRMR. Lai reports RMSEA
and CFI. Attributes identify the method and model df.

## Details

This targets discrepancies among latent covariances. The measurement
model defines the latent variables. Remap both estimated moments and
their covariance by variable name when path syntax changes their order.
CFI is unavailable if the corrected independence-model discrepancy is
zero. A zero or unstable SRMR Taylor denominator yields missing SRMR
results. Lai's equations 20–28 adjust the fitted target discrepancy for
the curvature of its minimized likelihood, keeping the unadjusted target
when subtraction would give a negative value. CFI divides the adjusted
target by the unadjusted independence discrepancy. Its standard error
uses both unadjusted discrepancy gradients. The structural target
depends on the measurement specification. Lai's method returns RMSEA and
CFI only and uses untruncated Wald limits for CFI. In a three-factor
design with one df at N = 400, nominal 90 loadings (99 usable of 100)
and .84 with .80 loadings (100 of 100). Zhang and Wu RMSEA coverage was
.90–.93. For Lai's method RMSEA coverage was .80–.82 (weak) and .86–.87
(strong), and CFI coverage was .77–.80 (weak) and .84–.86 (strong).
Small df can degrade the CFI interval even with normally distributed
data.

## References

Zhang, X., & Wu, H. (2024). Investigating structural model fit
evaluation. *Structural Equation Modeling, 31*, 863–881.
[doi:10.1080/10705511.2024.2350023](https://doi.org/10.1080/10705511.2024.2350023)
Lai, K. (2024). On the estimation of fit indices for the structural part
of a model. *Structural Equation Modeling, 31*, 1065–1082.
[doi:10.1080/10705511.2024.2371347](https://doi.org/10.1080/10705511.2024.2371347)

## See also

[`sem_fit_measures`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md)

## Examples

``` r
model <- "a =~ x1+x2+x3; b =~ x4+x5+x6; c =~ x7+x8+x9"
f <- lavaan::cfa(model, lavaan::HolzingerSwineford1939,
                 likelihood = "wishart")
sem_fit_structural(f, "b ~ a; c ~ b; a ~~ a")
#>  term       estimate
#>  chi_square 16.824  
#>  rmsea      0.405   
#>  cfi        0.652   
#>  srmr       0.139   
```
