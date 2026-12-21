# Sample Size for a Narrow Confidence Interval for the Squared Multiple Correlation Coefficient

Plans total sample size for a confidence interval for population
\\R^2\\. Specify a target mean width, or supply `assurance` to target
the probability that an interval will be no wider than the specified
full width. Monte Carlo simulation is the default for supported
full-width plans because the analytical approximation does not perform
uniformly across population values and design settings (Kelley, 2008).

## Usage

``` r
ss_aipe_R2(
  true_R2 = NULL,
  conf_level = 0.95,
  width = NULL,
  random_predictors = TRUE,
  which_width = "Full",
  p = NULL,
  assurance = NULL,
  method = "simulation",
  tol = 1e-09,
  G_initial = 500L,
  G = 10000L,
  seed = NULL
)
```

## Arguments

- true_R2:

  Population squared multiple correlation coefficient the sample size is
  planned for. The planner treats this value as the truth;
  [`ss_aipe_R2_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2_sensitivity.md)
  shows what the plan delivers when the truth (`true_R2` there) differs
  from the value planned with (`supposed_R2` there).

- conf_level:

  Nominal confidence level of the interval for population \\R^2\\
  (default .95).

- width:

  Target interval width in squared-correlation units. For example, .20
  is the full distance between the limits when `which_width = "Full"`.

- random_predictors:

  Logical. Use `TRUE` (default) for predictors sampled with the
  participants and `FALSE` to condition on a fixed predictor design. See
  *Random and fixed predictors*.

- which_width:

  Which width `width` refers to: `"Full"` (the default), the full width
  of the confidence interval; `"Lower"`, the distance from the planning
  value of sample \\R^2\\ to the lower limit; or `"Upper"`, the distance
  from the upper limit to the planning value. For both predictor
  designs, that value is
  [`expected_R2`](https://yelleknek.github.io/DMAR/reference/expected_R2.md),
  the mean under random sampling of the predictors and outcome. With
  fixed predictors the interval inverts the conditional noncentral *F*
  distribution at this same value. The mean sample \\R^2\\ conditional
  on a particular design matrix can differ. An abbreviation such as
  `"L"` stands for the value it begins. With a half-width, the function
  returns the smallest *N* such that the distance is no larger than
  `width` at that *N* and at every larger sample size. (The search
  begins at \\N = 2p + 3\\, so no such plan is smaller.) The distance to
  the upper limit does not fall steadily as *N* grows. With several
  predictors and a small *N* the expected sample \\R^2\\ is well above
  the population value and the upper limit is close to that expected
  value or below it, so the distance is small or negative; it rises to a
  maximum as *N* grows and then falls.
  [`expected_R2`](https://yelleknek.github.io/DMAR/reference/expected_R2.md)
  and [`ci_R2`](https://yelleknek.github.io/DMAR/reference/ci_R2.md)
  give the distance at any *N*. To confirm that the distance stays
  within `width`, the search needs limits at sample sizes several times
  the plan. If that bound exceeds 10,000,000 or the limits cannot be
  evaluated there, the function refuses the half-width request. For
  fixed predictors the noncentral *F* inversion uses a positive mixture
  of central beta probabilities at large noncentralities (see
  [`ci_nc_F`](https://yelleknek.github.io/DMAR/reference/ci_nc_F.md)).
  `assurance` can be used only with `"Full"`: given with `"Lower"` or
  `"Upper"` it is refused with an error, because the assurance step does
  not deliver the requested probability for a half-width.
  `method = "simulation"` is refused with a half-width as well.

- p:

  Number of predictors, excluding the intercept.

- assurance:

  Desired probability of obtaining a full interval no wider than
  `width`. For example, .80 targets a sufficiently narrow interval in 80
  percent of replications with two finite limits. The default `NULL`
  plans for the expected width. See *Checking a plan* to estimate
  success across all planned studies. Simulation accepts probabilities
  in (0, 1). The published analytic assurance calculation requires a
  probability of at least 0.50 and less than one.

- method:

  Sample-size computation. The default is `"simulation"` for full widths
  below one and population \\R^2\\ strictly between zero and one.
  Half-widths and the other supported boundary cases default to
  `"analytic"`. Explicit simulation requires a supported full width. Use
  `"analytic"` for the approximation.

- tol:

  Numerical tolerance for the analytical width comparisons and iterative
  calculations. Monte Carlo precision depends on the number of simulated
  data sets.

- G_initial:

  Number of simulated data sets per candidate sample size in the initial
  Monte Carlo search (default 500).

- G:

  Number of simulated data sets per candidate sample size in the final
  search (default 10,000). Explicit simulation counts apply only to
  simulation-based plans.

- seed:

  Optional whole-number seed for the entire simulation search. With the
  default `NULL`, the search draws from the current stream. A supplied
  seed reproduces the search under the same generator and restores the
  caller's random number state on exit. Analytical plans draw no random
  numbers.

## Value

A 1-row `data.frame` with columns `term` and `value`. The `term` value
is `"necessary_N"` and `value` is the planned total sample size. An
analytical full-width plan carries a note about simulation validation,
shown when the result is printed.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Random and fixed predictors

In an observational study that recruits a new sample of people, their
ages, test scores, and other measured predictors generally change from
one study to the next. This common social-science design calls for
`random_predictors = TRUE`. The interval allows for sampling both the
predictors and the outcome under joint multivariate normality.

With `random_predictors = FALSE`, repeated studies use the same
predictor values and allocation. Assigned dose levels with a fixed
number of participants per dose are one example. Conditioning inference
on a specified design matrix is another. The interval uses the
conditional noncentral *F* distribution under a linear model with
independent normal errors of constant variance. Choose the design that
matches the inference to be made. Measuring predictors before measuring
the outcome still allows those predictors to vary across new samples.
The analytical planner uses the random-design mean of sample \\R^2\\ as
a working value for both designs (Kelley, 2008; Kelley and Maxwell,
2008).

## Choosing a planning method

The width of an interval depends on the observed sample \\R^2\\. At the
same sample size, the widest interval can occur at an interior value.
Its location changes with sample size and the number of predictors. In
turn, the population \\R^2\\ determines how often different observed
values occur. This helps explain why the analytical approximation can be
conservative in some settings and fall short in others. Kelley (2008,
Figure 1 and pp. 534–537) develops the random-predictor procedure and
describes refinement by Monte Carlo simulation.

The search uses the interval width at the expected sample \\R^2\\ to
find a starting sample size. It then brackets the simulation target and
refines the bracket at integer sample sizes. If it cannot locate a
starting size through 10,000,000 observations or bracket the target in
the simulation, it reports the search limit. The initial search uses
`G_initial` data sets per candidate size. The final search uses `G`. The
selected size is an estimate of where the target is reached. This can
require fitting thousands of regressions. `method = "analytic"` is
useful for a quick analytical estimate. For a study based on that
estimate, validate the mean width or attained assurance by simulation at
the proposed sample size under the intended predictor design.

## Checking a plan

For a full-width plan, use
[`ss_aipe_R2_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2_sensitivity.md)
with `specified_N` to check the proposed sample size and nearby sizes.
For expected width, examine `mean_ci_width`. For assurance, count how
often the specified width is attained. Set both `random_predictors` and
`generate_random_predictors` to `TRUE` for a random design or both to
`FALSE` for a fixed design. In the latter case the sensitivity function
holds a calibrated predictor matrix fixed across replications and
resamples the outcome. It does not take a user-supplied design matrix.
Repeat the check over plausible population values if the planning value
is uncertain.

At small population effects the analytical assurance target can differ
materially from realized success. With three random normal predictors,
population R-squared .02, a .50 full-width target and .80 assurance, the
analytical procedure selects 19 cases. With 19 cases, by the exact
distribution of the sample \\R^2\\, an interval has two finite limits
with probability .979 and meets the target with probability .668, or
.682 among the intervals with two finite limits.

The search with `method = "simulation"` uses widths from replications
with two finite limits. Its assurance criterion is the proportion
meeting the width target *among those intervals*. If every planned study
counts, divide the number meeting the width target by the number
attempted. The example below shows both denominators. Report how many
intervals were available. An independent simulation at the chosen sample
size and its predecessor helps assess uncertainty in the recommendation.

Supply `seed` to reproduce a Monte Carlo search. Report the replication
counts and, for assurance, a binomial Monte Carlo interval for the
estimated probability. Increase the replication count when uncertainty
about that probability could change the choice of sample size. The
`planning_inputs` attribute records population R-squared, design, width
and assurance. `glance()` exposes the scalar inputs.

## References

Algina, J. & Olejnik, S. (2000). Determining sample size for accurate
estimation of the squared multiple correlation coefficient.
*Multivariate Behavioral Research, 35*, 119–137.
[doi:10.1207/s15327906mbr3501_5](https://doi.org/10.1207/s15327906mbr3501_5)

Kelley, K. (2007). Confidence intervals for standardized effect sizes:
Theory, application, and implementation. *Journal of Statistical
Software, 20*(8), 1–24.
[doi:10.18637/jss.v020.i08](https://doi.org/10.18637/jss.v020.i08)

Kelley, K. (2008). Sample size planning for the squared multiple
correlation coefficient: Accuracy in parameter estimation via narrow
confidence intervals. *Multivariate Behavioral Research, 43*, 524–555.
[doi:10.1080/00273170802490632](https://doi.org/10.1080/00273170802490632)

Kelley, K., & Maxwell, S. E. (2008). Sample size planning with
applications to multiple regression: Power and accuracy for omnibus and
targeted effects. In P. Alasuutari, L. Bickman, & J. Brannen (Eds.),
*The Sage handbook of social research methods* (pp. 166–192). Sage.

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge. (See Chapter 3 on \\R^2\\ as a model comparison effect
size.)

Steiger, J. H., & Fouladi, R. T. (1992). R2: A computer program for
interval estimation, power calculations, sample size estimation, and
hypothesis testing in multiple regression. *Behavior Research Methods,
Instruments, & Computers, 24*(4), 581–582.
[doi:10.3758/BF03203611](https://doi.org/10.3758/BF03203611)

## See also

[`ci_R2`](https://yelleknek.github.io/DMAR/reference/ci_R2.md),
[`expected_R2`](https://yelleknek.github.io/DMAR/reference/expected_R2.md),
[`ss_aipe_R2_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_R2_sensitivity.md)

[`design_consequences`](https://yelleknek.github.io/DMAR/reference/design_consequences.md)
for what a chosen design delivers: power, the Type S (sign) and Type M
(exaggeration) errors of the significance filter, and the expected
confidence interval width.

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# Measured predictors vary across new samples of participants. The small
# replication counts keep this example quick.
plan <- ss_aipe_R2(
  true_R2 = 0.12, p = 3, width = 0.50, assurance = 0.80,
  G_initial = 50L, G = 200L, seed = 113
)
plan
#>  term        value
#>  necessary_N 33   
#> 
#> Confidence level: 95%

# At a specified sample size, estimate assurance using a fresh seed.
# Use more replications for a reported study plan.
check <- ss_aipe_R2_sensitivity(
  true_R2 = 0.12, p = 3, width = 0.50, specified_N = plan[["value"]],
  random_predictors = TRUE, generate_random_predictors = TRUE,
  G = 200L, seed = 115, progress = FALSE
)
run <- attr(check, "simulation")
run[["width_target_probability"]] # Among intervals with two finite limits
#> [1] 0.8090452
met <- if (run[["returned"]] > 0L) {
  round(run[["width_target_probability"]]*run[["returned"]])
} else {
  0L
}
met/run[["attempted"]] # Across all planned studies
#> [1] 0.805
stats::binom.test(met, run[["attempted"]])[["conf.int"]]
#> [1] 0.7432143 0.8575081
#> attr(,"conf.level")
#> [1] 0.95
```
