# Sensitivity of a Latent R-Squared Plan to Its Population Assumptions

At a fixed sample size, simulate studies under the planning population
and each alternative population. Fit the original analysis model to
every study. Compare the chance of detecting a latent regression with
the accuracy of its profile-likelihood interval.

## Usage

``` r
ss_sem_R2_sensitivity(
  fit,
  scenarios = list(),
  specified_N = NULL,
  outcome = NULL,
  width = NULL,
  conf_level = NULL,
  alpha_level = NULL,
  G = 100L,
  seed = NULL
)
```

## Arguments

- fit:

  A fitted single-group continuous Gaussian maximum-likelihood `lavaan`
  SEM supported by
  [`ci_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ci_sem_R2.md),
  or a result from
  [`ss_power_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ss_sem_R2.md)
  or
  [`ss_aipe_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ss_sem_R2.md).
  With a plan, its selected sample size, outcome, test level, confidence
  level and target width supply the defaults.

- scenarios:

  Named list of fitted `lavaan` population models, or a single
  alternative fit. Each fit must meet the eligibility requirements of
  [`ci_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ci_sem_R2.md),
  including freely estimated target slopes. To represent a population
  with zero slopes, fit that syntax to population moments with zero
  association. Use the same observed variables, latent outcome and
  direct latent predictors. Ensure the latent variables represent
  comparable constructs in each population. The model-implied moments of
  each fit generate new samples, and its population latent R-squared is
  the coverage target. For example, vary indicator loadings or
  regression slopes. The first row, named `planning`, always uses the
  original fit for both generation and analysis.

- specified_N:

  Total sample size per simulated study. Required for a fitted SEM or a
  plan with no qualifying candidate sample size.

- outcome:

  Name of the endogenous latent factor. May be omitted when there is one
  eligible outcome or the supplied plan selects it.

- width:

  Optional target full confidence interval width on the R-squared scale.
  Pass the original width to evaluate the implications of
  misspecification for accuracy in parameter estimation (AIPE).

- conf_level:

  Confidence level for the profile interval. Defaults to the plan's
  level, or .95.

- alpha_level:

  Significance level for the likelihood-ratio test of all direct latent
  slopes equal to zero. Defaults to the plan's level, or .05.

- G:

  Number of attempted studies per population. Profile refitting can be
  computationally intensive. Use Monte Carlo uncertainty to judge the
  adequacy of the simulation size.

- seed:

  Optional integer seed. When supplied, the caller's random number state
  is restored on return.

## Value

A DMAR table with one row per population. `term` names the scenario.
`true_R2` is its generating latent R-squared. `power` is the number of
rejections divided by all attempted studies. Under a true zero effect
this estimates the false-positive probability. `tests_returned` shows
how many studies provided an evaluable test. `interval_availability` is
the proportion returning both endpoints, and `coverage_all` is the
proportion of attempts returning an interval that covers the true value.
`coverage_conditional` uses only returned intervals. Its difference from
the requested confidence level is `coverage_error_conditional`.
`mean_width` averages full widths over returned intervals, and
`width_assurance` is the proportion of all attempts returning an
interval at or below the target width. Columns ending in `_mcse` give
Monte Carlo standard errors. `power_change`, `mean_width_change` and
`width_assurance_change` subtract the planning row from the
corresponding scenario result. Positive width change means a wider
interval. Their Monte Carlo standard errors use independent samples in
the two rows being compared. When a plan supplied a target power or
assurance, `power_minus_target` or `width_assurance_minus_target` gives
the signed difference from that target. `mean_width_minus_target`
compares the average returned width with the requested full width.
Compare coverage alongside width when interpreting accuracy. Binomial
Monte Carlo standard errors are plug-in estimates and equal zero when
every attempt or no attempt has the event, even with a small simulation.

## Details

Samples are generated independently in scenario order at the same sample
size. Input parameter estimates are treated as population values. The
alternatives are researcher-specified possibilities for the data-
generating process and their results do not incorporate uncertainty
about how likely each possibility is. The fitted-SEM, generation and
profile-likelihood restrictions are described in
[`ss_aipe_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ss_sem_R2.md).
The example requires the suggested lavaan package.

## See also

[`ci_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ci_sem_R2.md),
[`ss_power_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ss_sem_R2.md),
[`ss_aipe_sem_R2()`](https://yelleknek.github.io/DMAR/reference/ss_sem_R2.md)

## Examples

``` r
# Compare a weak association with the joint null for two latent predictors.
# Each standardized measurement has error variance .20 in both populations.
model <- "X =~ 1*x; Z =~ 1*z; Y =~ 1*y
          x ~~ .20*x; z ~~ .20*z; y ~~ .20*y; Y ~ X + Z"
population <- function(r) {
  S <- diag(3)
  dimnames(S) <- rep(list(c("x", "z", "y")), 2)
  S["x", "y"] <- S["y", "x"] <- r
  lavaan::sem(model, sample.cov = S, sample.nobs = 1000,
              sample.cov.rescale = FALSE)
}
# Two attempts demonstrate the counts. Increase G for a design decision.
result <- ss_sem_R2_sensitivity(
  population(.10), list(zero_effect = population(0)),
  specified_N = 160, width = .25, G = 2, seed = 113
)
#> lavaan NOTE:  
#>    The sample_cov argument appears to be a correlation matrix (all variances 
#>    are 1), but the correlation= argument was not specified. If the intention 
#>    is to analyze a correlation matrix, use correlation = TRUE. To analyze it 
#>    as a covariance matrix (and to remove this note), set correlation = FALSE 
#>    explicitly.
#> lavaan NOTE:  
#>    The sample_cov argument appears to be a correlation matrix (all variances 
#>    are 1), but the correlation= argument was not specified. If the intention 
#>    is to analyze a correlation matrix, use correlation = TRUE. To analyze it 
#>    as a covariance matrix (and to remove this note), set correlation = FALSE 
#>    explicitly.
as.data.frame(result)[c(
  "term", "true_R2", "mean_estimate", "attempted", "tests_returned",
  "intervals_returned", "width_assurance"
)]
#>          term      true_R2 mean_estimate attempted tests_returned
#> 1    planning 1.562500e-02   0.041760317         2              2
#> 2 zero_effect 1.110223e-16   0.007360019         2              2
#>   intervals_returned width_assurance
#> 1                  2               1
#> 2                  2               1
```
