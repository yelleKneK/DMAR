# Small-Sample Corrections to Normal-Theory Covariance Model Fit

Applies a requested correction to the likelihood ratio statistic of a
continuous single-group covariance structure model. Herzog and Boomsma
(2009) studied these corrections at N = 50 to 200 under normal sampling.
The example requires the suggested package lavaan.

## Usage

``` r
sem_fit_small_sample(fit, correction, conf_level = 0.9)
```

## Arguments

- fit:

  A single-group continuous ML covariance model fitted with
  `likelihood = "wishart"` on complete observations or a covariance
  matrix. Its test uses \\N-1\\ times the minimum discrepancy.

- correction:

  One of `"swain"` (covariance structure), `"yuan"` (first-order factor
  model), or `"bartlett"` (unrestricted factor analysis, including an
  unrestricted single factor).

- conf_level:

  Confidence level for the noncentrality-based RMSEA interval, default
  0.90 as in the source study.

## Value

One row with sample and model dimensions, correction factor, original
and corrected statistics, p-value, RMSEA and interval, TLI, and CFI. TLI
and CFI are unavailable for a degenerate baseline.

## Details

The multiplier corrects the target model only. The independence model
statistic used for TLI and CFI retains its original scale. These
approximations depend on the distribution, dimension and model. A very
small or misspecified model can still have poor coverage.

## References

Herzog, W., & Boomsma, A. (2009). Small-sample robust estimators of
noncentrality-based and incremental model fit. *Structural Equation
Modeling, 16*, 1–27.
[doi:10.1080/10705510802561279](https://doi.org/10.1080/10705510802561279)

## See also

[`sem_fit_measures`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md)

## Examples

``` r
model <- "visual =~ x1+x2+x3+x4"
fit <- lavaan::cfa(model, lavaan::HolzingerSwineford1939,
                   likelihood = "wishart")
sem_fit_small_sample(fit, "swain")
#>  correction N   indicators factors df multiplier chisq  chisq_corrected p_value
#>  swain      301 4          1       2  0.993      11.759 11.677          0.0029 
#>  rmsea rmsea_ci_lower rmsea_ci_upper tli   cfi  
#>  0.127 0.063          0.202          0.807 0.936
#> 
#> Confidence level: 90%
```
