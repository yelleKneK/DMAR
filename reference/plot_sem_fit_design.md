# Plot RMSEA Interval Width and Power Across Sample Sizes

Displays two design quantities on separate scales at each planned sample
size. The interval-width curve evaluates the interval at the assumed
RMSEA. The power curve uses the noncentral chi-square distribution under
that RMSEA and the rejection threshold under the null RMSEA. The example
requires the suggested package ggplot2.

## Usage

``` r
plot_sem_fit_design(
  N,
  df,
  true_rmsea,
  null_rmsea = 0,
  conf_level = 0.9,
  alpha_level = 0.05
)
```

## Arguments

- N:

  Vector of planned sample sizes, each an integer of at least two.

- df:

  Positive integer degrees of freedom for the model.

- true_rmsea:

  Assumed population RMSEA, a nonnegative number.

- null_rmsea:

  RMSEA under the null hypothesis, zero by default.

- conf_level:

  Confidence level for the two-sided RMSEA interval.

- alpha_level:

  Significance level for the one-sided power calculation.

## Value

A ggplot with the numeric design data in its `data` component. The
`quantity` column identifies each curve and `value` gives its height at
the sample size in `N`.

## Details

Both curves use \\N - 1\\ as the sample multiplier, as in
[`ci_rmsea`](https://yelleknek.github.io/DMAR/reference/ci_rmsea.md) and
[`ss_power_sem`](https://yelleknek.github.io/DMAR/reference/ss_power_sem.md).
Power is for detecting worse fit when the assumed RMSEA exceeds the
null, and better fit when it is smaller. At equality the rejection
probability is the nominal significance level. The interval width is the
same plug-in design quantity used in
[`ss_aipe_rmsea`](https://yelleknek.github.io/DMAR/reference/ss_aipe_rmsea.md).
It is evaluated at the assumed RMSEA, without averaging over future
samples.

## References

Lin, T.-Y., & Weng, L.-J. (2014). Graphical extension of sample size
planning with AIPE on RMSEA using R. *Structural Equation Modeling, 21*,
482–490.
[doi:10.1080/10705511.2014.915380](https://doi.org/10.1080/10705511.2014.915380)

## Examples

``` r
plot_sem_fit_design(seq(100, 500, 50), df = 24, true_rmsea = 0.05)
```
