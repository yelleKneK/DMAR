# Average and Instantaneous Rates for Fitted Change Trajectories

Summarize how quickly a fitted trajectory changes over an interval or at
a specified instant. An interval rate is the difference in fitted
outcome between endpoints divided by elapsed time. It also equals the
time average of the derivative on that interval for a smooth trajectory.
A straight-line slope on the observation occasions can estimate a
different quantity when the curve bends.

## Usage

``` r
average_rate_of_change(
  fit,
  start,
  end = NULL,
  level = c("unit", "mean_units", "fixed")
)
```

## Arguments

- fit:

  A result from
  [`analysis_of_change`](https://yelleknek.github.io/DMAR/reference/analysis_of_change.md).

- start:

  Numeric initial time, or times at which to evaluate instantaneous
  change if `end` is omitted.

- end:

  Optional finite endpoints. Supply one per starting time. Each endpoint
  must be strictly later than its corresponding start.

- level:

  Which trajectory to evaluate. `"unit"` reports fitted individual
  curves. `"mean_units"` averages their rates with equal weight per
  fitted unit. `"fixed"` uses the fixed effects (mean coefficients for
  two-stage fits). Averaging coefficients and averaging rates can give
  different answers for nonlinear models.

## Value

A table of starting and ending times, kind and level of rate, unit
identifier where applicable, and estimated rate of change.

## Details

The returned rates are fitted-curve summaries in outcome units per time
unit. The original measurement scale and time origin apply. For
mixed-effects fits, individual coefficients are conditional predictions.
For older saved fits without retained identifiers, the reported unit
numbers index the rows of the retained coefficient matrix.

## References

Kelley, K. (2003). *Delineating the average rate of change and
consequences of fitting an incorrect growth model*. Master's thesis,
University of Notre Dame.

Kelley, K., & Maxwell, S. E. (2008). Delineating the average rate of
change in longitudinal models. *Journal of Educational and Behavioral
Statistics, 33*, 307–332.
[doi:10.3102/1076998607306074](https://doi.org/10.3102/1076998607306074)

Kelley, K., & Maxwell, S. E. (2009). The average rate of change for
continuous time models. *Behavior Research Methods, 41*, 268–278.
[doi:10.3758/BRM.41.2.268](https://doi.org/10.3758/BRM.41.2.268)

## See also

[`analysis_of_change`](https://yelleknek.github.io/DMAR/reference/analysis_of_change.md)

## Examples

``` r
dat <- expand.grid(id = 1:3, time = 0:4)
dat$y <- with(dat, id + time + id*time^2 + 0.01*sin(time))
fit <- analysis_of_change(dat,
  id = "id", time = "time", outcome = "y",
  model = "polynomial", order = 2L
)
average_rate_of_change(fit, start = 1, end = 3)
#>  start end kind    level unit estimate
#>  1     3   average unit  1    4.998   
#>  1     3   average unit  2    8.998   
#>  1     3   average unit  3    12.998  
```
