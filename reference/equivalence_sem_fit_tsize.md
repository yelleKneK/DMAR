# T-Size RMSEA and CFI for a Single-Group Covariance Model

Bounds population misfit using the normal-theory likelihood-ratio
statistics for a target model and its independence baseline.

## Usage

``` r
equivalence_sem_fit_tsize(
  chisq,
  df,
  N,
  baseline_chisq,
  p,
  alpha_level = 0.05,
  reference_values = FALSE
)
```

## Arguments

- chisq:

  Normal-theory likelihood-ratio statistic for the target model.

- df:

  Positive degrees of freedom of the target model.

- N:

  Number of independent complete observations.

- baseline_chisq:

  Normal-theory statistic for the independence model for the same
  observations, indicators and covariance likelihood.

- p:

  Number of observed continuous variables. The reference estimates all
  variances freely and fixes covariances to zero.

- alpha_level:

  One-sided error probability, default 0.05.

- reference_values:

  Logical. With `TRUE`, attach the adjusted reference values from Tables
  1 and 2 of Yuan et al. (2016). The authors calibrated those
  regressions at `alpha_level = 0.05`.

## Value

A table containing the conventional index (`estimate`), the T-size bound
(`bound`), its `direction` and the `conf_level`. The `reference_values`
attribute, when requested, contains the conventional and adjusted values
for each index. The adjusted value is missing outside the published
numerical ranges.

## Details

T-size RMSEA is the one-sided upper bound on the population RMSEA using
the \\N-1\\ convention. T-size CFI is a conservative lower bound
obtained from simultaneous bounds on the target and baseline
noncentralities using a Bonferroni adjustment. The bounds use numerical
inversion of the noncentral chi-square distribution. This improves on
the Venables approximation used in the authors' example code. At the
boundary an unavailable upper or lower noncentrality is set to zero. A
zero denominator leaves the corresponding CFI undefined.

The optional reference table transforms four conventional reference
values for each index with the published regression coefficients. These
are descriptive mappings. Their use requires a substantive choice of an
acceptable degree of misfit. The RMSEA regression used 1 to 100 df and
sample sizes 30 to 3000. The CFI calibration used the same range of
sample sizes, 2 to 10 factors, 2 to 5 items per factor and a generating
correlation of 0.5 for each item pair. Interpolation inside those
numerical ranges can still differ from a study's measurement design.

## References

Yuan, K.-H., Chan, W., Marcoulides, G. A., & Bentler, P. M. (2016).
Assessing structural equation models by equivalence testing with
adjusted fit indexes. *Structural Equation Modeling, 23*, 319–330.
[doi:10.1080/10705511.2015.1065414](https://doi.org/10.1080/10705511.2015.1065414)

## See also

[`equivalence_rmsea`](https://yelleknek.github.io/DMAR/reference/equivalence_rmsea.md)

## Examples

``` r
x <- equivalence_sem_fit_tsize(28.098, 23, 145, 502.279, 9,
                              reference_values = TRUE)
x
#>  term  estimate bound direction conf_level
#>  rmsea 0.039    0.083 upper     0.950     
#>  cfi   0.989    0.931 lower     0.950     
#> 
#> Confidence level: 95%
attr(x, "reference_values")
#>   index conventional   adjusted
#> 1 rmsea         0.01 0.06877395
#> 2 rmsea         0.05 0.09066032
#> 3 rmsea         0.08 0.11636622
#> 4 rmsea         0.10 0.13487302
#> 5   cfi         0.99 0.94115558
#> 6   cfi         0.95 0.87417498
#> 7   cfi         0.92 0.82833795
#> 8   cfi         0.90 0.79812460
```
