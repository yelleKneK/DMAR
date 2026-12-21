# Plot Prior, Likelihood and Posterior for a Bayesian t Analysis

Draw all three curves on the standardized effect scale of an existing
one-sample, paired, or pooled-independent Bayesian t result.

## Usage

``` r
plot_bayes_t(x, xlim = NULL)
```

## Arguments

- x:

  A fitted result from
  [`bayes_one_sample_t`](https://yelleknek.github.io/DMAR/reference/bayes_one_sample_t.md),
  [`bayes_paired_t`](https://yelleknek.github.io/DMAR/reference/bayes_paired_t.md),
  or
  [`bayes_independent_t`](https://yelleknek.github.io/DMAR/reference/bayes_independent_t.md).

- xlim:

  Optional pair of increasing finite limits on standardized effect.

## Value

A ggplot whose data contain standardized effect, curve and density.

## Details

The likelihood of the observed t statistic is plotted as a density over
the effect. Its normalizing integral is the mean of the square root of a
chi-square variable divided by its degrees of freedom (with the ratio
inside the square root), divided by the square root of the effective
sample size. The posterior ordinate comes directly from the fitted
numerical integration. The plotted range can omit probability in the
tails.

## Examples

``` r
fit <- bayes_one_sample_t(c(1.3, 2.1, 1.4, 2.3, 1.6),
  prior_mean = .2,
  prior_sd = .4
)
plot_bayes_t(fit)
```
