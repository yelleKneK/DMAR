# Profile Likelihood Confidence Interval for a Latent Regression R Squared

Estimate the proportion of variation in a latent outcome explained
jointly by its latent predictors. Pass the fitted maximum likelihood
model directly. The example requires the suggested package lavaan.

## Usage

``` r
ci_sem_R2(fit, outcome = NULL, conf_level = 0.95)
```

## Arguments

- fit:

  A fitted single-group, single-level
  [`lavaan::sem()`](https://rdrr.io/pkg/lavaan/man/sem.html) model with
  continuous indicators and an ordinary normal-theory maximum
  likelihood. The model may include a mean structure. Complete-data,
  listwise and full-information ML fits use their original observations
  or sample moments.

- outcome:

  Name of the latent outcome. May be omitted when exactly one latent
  variable has structural regression paths.

- conf_level:

  Confidence level for the two-sided interval.

## Value

A one-row table with the outcome, `estimate`, `ci_lower`, `ci_upper`,
the joint zero-slopes test (`LR_zero`, `df_zero`, `p_value`),
`interval_status` and `variance_at_zero`. The values are on the R
squared scale. `interval_status` is `interior` when both limits are
likelihood-ratio crossings, `includes_zero` when the lower limit is
zero, `reaches_one` when the upper limit is one, and `zero_to_one` when
both hold. `variance_at_zero` names any variable whose free variance
rests at zero at a limit, with that limit, and is otherwise missing. If
both the estimate and joint test are available but endpoint computation
fails, the `dmar_computation_failed` condition has a `partial_result`
field. Its one-row table retains the estimate and joint test with
missing limits and status `endpoint_unverified`. A handler can access
this table as `e$partial_result`. Failures before the joint test is
verified do not supply a partial result.

## Details

For a latent regression with slope vector b, exogenous latent predictor
covariance matrix P, and disturbance variance v, the target is
\\b'Pb/(b'Pb+v)\\. At each proposed R squared the constraint fixes this
fraction. All other free measurement and structural parameters are
estimated again under the original likelihood. The upper limit is where
twice the loss in log likelihood reaches the one-degree-of-freedom
chi-square critical value. With one predictor the lower limit is found
the same way; with two or more it inverts the joint test of zero slopes,
as described below. This is an asymptotic interval for an identified
model with an interior solution.

The selected outcome must have freely estimated slopes on exogenous
latent predictors with positive definite covariance and disturbances
uncorrelated with those predictors. The outcome cannot itself be a
higher-order factor's indicator. Fixed measurement scales and fixed
predictor covariances are allowed. The model must have no equality or
inequality constraints across free parameters or user-specified
parameter bounds. The method uses joint ML. Robust, weighted, clustered,
ordinal and structural-after-measurement fits require other inference.

At zero explained variance all slopes equal zero. The function refits
that nested model and uses one degree of freedom per freely estimated
slope. With one predictor, the signed standardized slope is a regular
parameter. When its interval includes zero, the R squared interval
starts at zero; its upper limit comes from the farther of the two signed
profile limits. With two or more predictors, zero explained variance is
the single point at which every slope is zero, and there the likelihood
ratio has one degree of freedom per slope rather than one. The lower
limit therefore inverts the joint test: it is zero when the joint test
retains zero at the interval's confidence level, and otherwise the R
squared at which twice the loss in log likelihood reaches the chi-square
critical value with one degree of freedom per slope. A lower limit from
the one-degree-of-freedom value would exclude a population R squared of
zero far more often than the confidence level allows. The upper limit
inverts the one-degree-of-freedom statistic, as it does for one
predictor.

At the opposite boundary, R squared of one, the outcome disturbance
variance is zero. The upper limit is one when the likelihood ratio there
does not exceed the cutoff. If an initial endpoint search fails, the
function retries from nearby admissible fits. For one predictor, it can
express the signed slope using the outcome's total variance and shorten
a failed search step to find a verified interior crossing. When these
searches still meet an inadmissible constrained fit, each constrained
maximum is taken over the admissible parameter space, with every free
variance at or above zero. The unrestricted fit must then lie inside
that space. A variance resting at zero at a reported limit is named in
`variance_at_zero`, after a check that moving it into the interior
lowers the likelihood. The chi-square reference assumes population
parameters inside the space; a population variance of zero changes the
reference distribution. A numerical refusal alone does not establish a
boundary. A fit with singular information also produces a refusal,
including measurement blocks that lose identification when all slopes
are zero. Weak identification and small samples can impair the
chi-square approximation even when both endpoints are found. The nominal
confidence level applies to the regular likelihood approximation. With
two or more predictors and a population R squared of zero, the interval
covers zero exactly when the joint test retains it, so its coverage
there is one minus the actual size of that test. With weak loadings at
small N the joint test rejects a true zero more often than its nominal
level, and coverage at zero falls below the confidence level. In
normal-data simulations with two or three correlated latent predictors,
each measured by three indicators, the 95 percent interval covered a
zero R squared in .90 to .92 of the samples with a usable fit when the
standardized loadings were .5 and N = 150, and in .93 to .96 with
loadings of .8 or N = 400. At each nonzero R squared studied (.02 to
.15) it covered in at least .96, and it was at most 16 percent wider
than an interval with one-degree-of-freedom limits on both sides.

## References

Cheung, M. W.-L. (2009). Constructing approximate confidence intervals
for parameters with structural equation models. *Structural Equation
Modeling, 16*, 267–294.
[doi:10.1080/10705510902751291](https://doi.org/10.1080/10705510902751291)

## See also

[`ci_R2`](https://yelleknek.github.io/DMAR/reference/ci_R2.md) for
ordinary multiple regression and
[`sem_sam_standardized`](https://yelleknek.github.io/DMAR/reference/sem_sam_standardized.md)
for standardized two-stage paths.

## Examples

``` r
model <- "visual =~ x1 + x2 + x3
          textual =~ x4 + x5 + x6
          textual ~ visual"
fit <- lavaan::sem(model, data = lavaan::HolzingerSwineford1939)
ci_sem_R2(fit, outcome = "textual")
#>  term    estimate ci_lower ci_upper LR_zero df_zero p_value  interval_status
#>  textual 0.212    0.108    0.333    35.581  1       < 0.0001 interior       
#>  variance_at_zero
#>  <NA>            
#> 
#> Confidence level: 95%
```
