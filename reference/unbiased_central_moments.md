# Unbiased Third and Fourth Central Moments

Estimate the third and fourth population central moments from
independent observations using the finite-sample h-statistics.

## Usage

``` r
unbiased_central_moments(data)
```

## Arguments

- data:

  A numeric vector of at least four finite scores. The mean may be
  positive, zero, or negative.

## Value

A named numeric vector. Its elements `mu_3` and `mu_4` are in cubed and
fourth-power score units respectively. An estimate outside the numeric
range in those units raises `dmar_numeric_range`.

## Details

These are the unbiased moment estimates used by
[`mr_cv`](https://yelleknek.github.io/DMAR/reference/mr_cv.md). The
fourth central moment estimator differs from the consistent cumulant
construction \\k_4 + 3k_2^2\\.

## References

Kelley, K., Darku, F. B., & Chattopadhyay, B. (2018). Accuracy in
parameter estimation for a general class of effect sizes: A sequential
approach. *Psychological Methods, 23*(2), 226–243.
[doi:10.1037/met0000127](https://doi.org/10.1037/met0000127)

## Examples

``` r
unbiased_central_moments(c(-3, -1, 0, 1, 3))
#> mu_3 mu_4 
#>    0   53 
```
