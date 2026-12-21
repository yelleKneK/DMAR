# Estimate the Asymptotic Variance of a Coefficient of Variation

Estimate the variance of the limiting distribution of the sample
coefficient of variation multiplied by the square root of the sample
size after centering at the population coefficient.

## Usage

``` r
cv_asymptotic_variance(data)
```

## Arguments

- data:

  A numeric vector of at least four finite observations with a positive
  mean. A nonpositive or numerically zero mean raises
  `dmar_mean_nonpositive`.

## Value

A number, the raw Equation 32 estimate reported as `v2_n` by
[`mr_cv`](https://yelleknek.github.io/DMAR/reference/mr_cv.md), before
its stopping-rule bound. Dividing by the sample size gives the
first-order variance estimate of the sample coefficient of variation.
Zero and negative estimates are retained and are unusable for the
stopping rule.

## Details

The expression uses the sample variance and the unbiased third and
fourth central moments. For the normal-theory variance based on
parameters, see
[`var_cv`](https://yelleknek.github.io/DMAR/reference/var_cv.md).

## References

Kelley, K., Darku, F. B., & Chattopadhyay, B. (2018). Accuracy in
parameter estimation for a general class of effect sizes: A sequential
approach. *Psychological Methods, 23*(2), 226–243.
[doi:10.1037/met0000127](https://doi.org/10.1037/met0000127)

## Examples

``` r
cv_asymptotic_variance(c(3, 5, 6, 9, 15, 19))
#> [1] 0.02472601
```
