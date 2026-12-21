# Cohen's *h* Effect Size for a Difference Between Two Proportions

Computes Cohen's *h*, the effect size for the difference between two
proportions on the arcsine (variance-stabilizing) scale, \$\$h =
\varphi_1 - \varphi_2, \qquad \varphi_i = 2\\\arcsin\\\sqrt{p_i}.\$\$
The arcsine transform spaces proportions so that a given *h* carries the
same detectability wherever the proportions sit, which a raw difference
\\p_1 - p_2\\ does not: a shift from .01 to .05 is easier to detect than
one from .41 to .45, and *h* reflects that while the raw difference does
not. Cohen's *h* is the proportion analog of the standardized mean
difference ([`smd`](https://yelleknek.github.io/DMAR/reference/smd.md)):
the effect size on which power and sample size planning for a difference
between two proportions is conventionally based.

## Usage

``` r
cohen_h(p_1, p_2)
```

## Arguments

- p_1, p_2:

  The two proportions, each in \\\[0, 1\]\\. `h` is \\\varphi(p_1) -
  \varphi(p_2)\\, so it is positive when `p_1` is the larger.

## Value

A 1-row `data.frame` with columns `term` and `value`; `term` is
`"cohen_h"` and `value` is the signed effect size.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

*Cohen's h is a population quantity*: supplied with population
proportions it returns the population value, supplied with sample
proportions it returns the corresponding sample value. It is signed,
positive when `p_1` exceeds `p_2`; its magnitude
[`abs()`](https://rdrr.io/r/base/MathFun.html) is the size of the effect
irrespective of direction.

## References

Cohen, J. (1988). *Statistical power analysis for the behavioral
sciences* (2nd ed.). Hillsdale, NJ: Lawrence Erlbaum. (See Chapter 6.)

## See also

[`smd`](https://yelleknek.github.io/DMAR/reference/smd.md) for the
standardized mean difference,
[`cohen_f`](https://yelleknek.github.io/DMAR/reference/cohen_f.md),
[`ci_proportion`](https://yelleknek.github.io/DMAR/reference/ci_proportion.md)

Other effect size estimates:
[`cles()`](https://yelleknek.github.io/DMAR/reference/cles.md),
[`cliff_delta()`](https://yelleknek.github.io/DMAR/reference/cliff_delta.md),
[`cohen_f()`](https://yelleknek.github.io/DMAR/reference/cohen_f.md),
[`correction_for_attenuation()`](https://yelleknek.github.io/DMAR/reference/correction_for_attenuation.md),
[`eta_squared()`](https://yelleknek.github.io/DMAR/reference/eta_squared.md),
[`eta_squared_generalized()`](https://yelleknek.github.io/DMAR/reference/eta_squared_generalized.md),
[`expected_partial_r()`](https://yelleknek.github.io/DMAR/reference/expected_partial_r.md),
[`expected_r()`](https://yelleknek.github.io/DMAR/reference/expected_r.md),
[`expected_smd()`](https://yelleknek.github.io/DMAR/reference/expected_smd.md),
[`nnt_from_smd()`](https://yelleknek.github.io/DMAR/reference/nnt_from_smd.md),
[`omega_squared()`](https://yelleknek.github.io/DMAR/reference/omega_squared.md),
[`probability_of_superiority_paired()`](https://yelleknek.github.io/DMAR/reference/probability_of_superiority_paired.md),
[`proportion_of_superiority()`](https://yelleknek.github.io/DMAR/reference/proportion_of_superiority.md),
[`responder_analysis()`](https://yelleknek.github.io/DMAR/reference/responder_analysis.md),
[`smd_trimmed()`](https://yelleknek.github.io/DMAR/reference/smd_trimmed.md),
[`unbiased_R2()`](https://yelleknek.github.io/DMAR/reference/unbiased_R2.md),
[`vargha_delaney_A()`](https://yelleknek.github.io/DMAR/reference/vargha_delaney_A.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# A shift from .40 to .55.
cohen_h(p_1 = 0.55, p_2 = 0.40)
#>  term    value
#>  cohen_h 0.302

# The same raw difference near the floor is a larger h, since a difference is
# easier to detect where the proportions are small.
cohen_h(p_1 = 0.20, p_2 = 0.05)
#>  term    value
#>  cohen_h 0.476

# Its magnitude is the size irrespective of direction.
abs(cohen_h(p_1 = 0.40, p_2 = 0.55)$value)
#> [1] 0.3015253
```
