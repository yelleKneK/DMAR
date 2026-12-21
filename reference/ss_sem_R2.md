# Plan Sample Size for a Latent Regression R Squared

Evaluate candidate sample sizes for the joint test of zero latent
regression slopes or for accuracy in parameter estimation (AIPE). Both
functions take a fitted SEM and repeatedly refit its measurement and
structural model.

## Usage

``` r
ss_power_sem_R2(
  fit,
  candidate_N,
  outcome = NULL,
  desired_power = 0.8,
  alpha_level = 0.05,
  G = 100L,
  seed = NULL
)

ss_aipe_sem_R2(
  fit,
  candidate_N,
  width,
  outcome = NULL,
  conf_level = 0.95,
  assurance = 0.8,
  alpha_level = 0.05,
  G = 100L,
  seed = NULL
)
```

## Arguments

- fit:

  A fitted model supported by
  [`ci_sem_R2`](https://yelleknek.github.io/DMAR/reference/ci_sem_R2.md).
  The model- implied covariance and means define the planning
  population. Supply a pilot fit or fit the intended model to
  hypothesized population moments.

- candidate_N:

  Vector of total sample sizes to evaluate. Each must exceed the number
  of observed variables. A single value evaluates a design at a fixed
  sample size.

- outcome:

  Name of the latent outcome. May be omitted when the model has one
  latent regression outcome.

- desired_power:

  Desired probability of returning a joint zero-slopes likelihood-ratio
  test that rejects at `alpha_level`.

- alpha_level:

  Significance level of the joint test. There is one degree of freedom
  per freely estimated predictor slope.

- G:

  Number of attempted studies per candidate sample size. With `G = 100`,
  the Monte Carlo standard error of a probability near .50 is .05.
  Endpoint profiling can require many constrained fits per study.

- seed:

  Optional integer seed. Supplying a seed restores the caller's random
  number state on return.

- width:

  Target full interval width, in squared-correlation units. For example,
  .20 means that the upper and lower limits differ by .20.

- conf_level:

  Nominal confidence level for the profile interval.

- assurance:

  Desired probability that an attempted study returns two limits at most
  `width` apart. Default .80. An attempt that returns no interval counts
  as not meeting the target. With `NULL`, select on mean full width
  among the intervals returned. An attempt without an interval has no
  observed width and does not enter that mean, so this conditional
  criterion can select a size at which many attempts return no interval.
  A warning then states how many attempts at the selected size returned
  no interval.

## Value

A DMAR table with one row per candidate. `necessary_N` repeats the
smallest evaluated size meeting the criterion, or is missing if none
qualified. `specified_N` is the size evaluated on that row. `true_R2` is
the generating population value. `estimates_returned`, `tests_returned`,
and `intervals_returned` count available results. `power` divides
rejections by all attempts. For AIPE, `interval_availability` divides
the intervals returned by all attempts, `mean_width` averages full
widths among returned intervals, `width_assurance` divides the number
meeting the width target by all attempts, and `covered_and_narrow`
counts intervals that both covered the truth and met the target.
`coverage_conditional` is coverage among intervals returned, while
`coverage_all` is the chance an attempt returns a covering interval.
`endpoint_failed` counts numerical endpoint failures after a successful
test. Columns ending in `_mcse` estimate Monte Carlo standard errors. A
zero estimated probability standard error at zero or all successes
reflects the plug-in formula. The paired columns ending in `_mc_lower`
and `_mc_upper` give exact binomial 95 percent Monte Carlo intervals for
rejection, interval availability, width assurance, and coverage
conditional on obtaining an interval. These quantify simulation
uncertainty at each evaluated size. The lines printed beneath an AIPE
plan are kept in its `analysis_notes` attribute. The power-only planner
skips latent R-squared interval calculations.

## Details

Participants are independent draws from a multivariate normal
population. Complete-data sample covariances and, where applicable,
means are drawn from their joint sampling distribution. There are no
fixed observed predictors, auxiliary variables, or simulated missing
responses. A pilot fit obtained by full-information ML can supply
population moments for this complete-data design. Input parameter values
are treated as known. An alternative generating fit can be evaluated at
the selected sample size with
[`ss_sem_R2_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_sem_R2_sensitivity.md).

Power uses the unrestricted fit and its joint zero-slopes restriction.
At a population R squared of zero, the rejection rate estimates the
false-positive probability. The AIPE planner uses the same profile
endpoints as
[`ci_sem_R2`](https://yelleknek.github.io/DMAR/reference/ci_sem_R2.md).
With two or more slopes, an interval starts at zero whenever the joint
test retains zero at the interval's confidence level. Weak measurement
can yield unusable fits or endpoints, and those attempts return no
interval. Estimated coverage, availability and width should be
considered together when judging accuracy. For the selected size, lines
beneath the table state the attempted studies, how many returned an
interval and why the others did not, the mean full width among those
returned, and how many attempts returned an interval meeting the target.
Under weak measurement, a size chosen by mean width alone can leave many
planned studies without an interval. The simulations can assess coverage
under the supplied population but cannot guarantee nominal coverage
under other populations.

The first candidate in ascending order reaching the specified criterion
is selected. Candidates have independent Monte Carlo draws. Neighboring
sample sizes can cross the target because of simulation error.
Re-evaluate promising sizes with more attempts and a fresh seed. The
example requires the suggested lavaan package.

## References

Lai, K., & Kelley, K. (2011). Accuracy in parameter estimation for
targeted effects in structural equation modeling: Sample size planning
for narrow confidence intervals. *Psychological Methods, 16*, 127–148.
[doi:10.1037/a0021764](https://doi.org/10.1037/a0021764)

## See also

[`ci_sem_R2`](https://yelleknek.github.io/DMAR/reference/ci_sem_R2.md),
[`ss_sem_R2_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_sem_R2_sensitivity.md),
[`ss_aipe_R2`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2.md),
[`ss_power_R2`](https://yelleknek.github.io/DMAR/reference/ss_power_R2.md).

## Examples

``` r
# Use correlations among three cognitive tests as pilot moments. Assume a
# measurement error variance of .20 for each standardized score.
scores <- holzinger_swineford[c("t1_visual_perception", "t2_cubes",
                                "t10_addition")]
S <- stats::cor(scores)
dimnames(S) <- rep(list(c("visual", "cubes", "addition")), 2)
model <- "V =~ 1*visual; C =~ 1*cubes; A =~ 1*addition
          visual ~~ .20*visual; cubes ~~ .20*cubes; addition ~~ .20*addition
          A ~ V + C"
fit <- lavaan::sem(model, sample.cov = S, sample.nobs = nrow(scores),
                   sample.cov.rescale = FALSE)
#> lavaan NOTE:  
#>    The sample_cov argument appears to be a correlation matrix (all variances 
#>    are 1), but the correlation= argument was not specified. If the intention 
#>    is to analyze a correlation matrix, use correlation = TRUE. To analyze it 
#>    as a covariance matrix (and to remove this note), set correlation = FALSE 
#>    explicitly.
# Two attempts illustrate the output. Increase G for a design decision.
p <- ss_power_sem_R2(fit, candidate_N = c(100, 300), G = 2, seed = 113)
as.data.frame(p)[c("specified_N", "tests_returned", "power", "power_mcse")]
#>   specified_N tests_returned power power_mcse
#> 1         100              2     0          0
#> 2         300              2     0          0
a <- ss_aipe_sem_R2(fit, candidate_N = 100, width = .25, G = 2, seed = 113)
# Attempts without an interval count against availability and assurance.
as.data.frame(a)[c("attempted", "intervals_returned",
                   "interval_availability", "coverage_all",
                   "width_assurance")]
#>   attempted intervals_returned interval_availability coverage_all
#> 1         2                  2                     1            1
#>   width_assurance
#> 1             0.5
```
