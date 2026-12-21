# Estimate the Sampling Variance of Pearson Correlation From Paired Data

Use the empirical influence function when fourth moments of the joint
distribution are finite and observations are independent.

## Usage

``` r
var_r_empirical(x, y)
```

## Arguments

- x, y:

  Paired finite numeric vectors of equal length, at least four.

## Value

A table giving N, the correlation, and estimated raw and
Fisher-transformed sampling variances.

## Details

Standardize both variables using empirical moments with divisor N. For
standardized observations u and v and correlation r, the influence is
u\*v - r\*(u^2 + v^2)/2. Its sample variance divided by N estimates the
first-order variance. The Fisher-transformed variance follows by the
delta method. For perfect correlation the Fisher transform is undefined
and its variance is returned as missing.

## References

Duncan, G. T., & Layard, M. W. J. (1973). A Monte-Carlo study of
asymptotically robust tests for correlation coefficients. *Biometrika,
60*, 551–558.
[doi:10.1093/biomet/60.3.551](https://doi.org/10.1093/biomet/60.3.551)

## See also

[`var_r`](https://yelleknek.github.io/DMAR/reference/var_r.md)

## Examples

``` r
var_r_empirical(mtcars$wt, mtcars$mpg)
#>  term         value 
#>  N            32    
#>  r            -0.868
#>  var_r        0.001 
#>  var_fisher_z 0.017 
```
