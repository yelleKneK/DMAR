# Sample Size for Accurate Estimation of a Set of SEM Parameters

Determine the necessary sample size for a structural equation model
study so that the confidence interval for every parameter of interest is
sufficiently narrow in the same study, or, given a sample size, return
how narrow the set of intervals can be expected to be. This is the
accuracy in parameter estimation (AIPE) counterpart of
[`ss_power_composite_sem`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_sem.md):
where that function plans for every parameter to be statistically
significant jointly, this one plans for every parameter to be estimated
with a confidence interval no wider than desired, the goal when the
research questions concern the magnitudes of the effects rather than
their existence. The parameters of interest are any labeled parameters
of a lavaan analysis model, structural paths, loadings, covariances, or
quantities defined with `:=` such as an indirect effect, and any subset
of them can make up the set.

## Usage

``` r
ss_aipe_composite_sem(
  model,
  true_cov_matrix = NULL,
  true_model = NULL,
  true_mean = NULL,
  parameters = NULL,
  width,
  conf_level = 0.95,
  assurance = NULL,
  specified_N = NULL,
  G = 1000L,
  seed = NULL,
  ...
)
```

## Arguments

- model:

  A single character string giving the free analysis model in lavaan
  model syntax (see
  [`model.syntax`](https://rdrr.io/pkg/lavaan/man/model.syntax.html)),
  the model that would be fit to the data. Each parameter of interest
  must carry a parameter label so it can be referred to by name, for
  example `"f2 ~ b*f1"` labels the structural path `b`, and
  `"ab := a*b"` defines an indirect effect from the labeled paths `a`
  and `b`.

- true_cov_matrix:

  Population covariance matrix of the observed variables, with row and
  column names matching the observed variables in `model`. It is
  typically obtained from a fully fixed population model via
  [`cov_sem`](https://yelleknek.github.io/DMAR/reference/cov_sem.md).
  Supply exactly one of `true_cov_matrix` or `true_model`.

- true_model:

  A single character string giving the population model in lavaan model
  syntax with every parameter fixed to its population value, from which
  [`cov_sem`](https://yelleknek.github.io/DMAR/reference/cov_sem.md)
  derives `true_cov_matrix` (and the population means, when the model
  has a mean structure). The fixed values are values the researcher
  posits (from theory, prior studies, or pilot data), never sample
  estimates. Supply exactly one of `true_cov_matrix` or `true_model`.

- true_mean:

  Optional population means of the observed variables, used with
  `true_cov_matrix`: a named numeric vector with one entry per observed
  variable, or an unnamed vector in the row order of `true_cov_matrix`.
  The default `NULL` is zero means. Means matter only when the analysis
  model has a mean structure (an intercept term such as `s ~ 1`, as in a
  latent growth curve model); when `true_model` is supplied its mean
  structure provides the means and `true_mean` must not also be given.

- parameters:

  Character vector of the parameter labels that make up the set. The
  default `NULL` uses every user-labeled parameter in `model`, in order
  of appearance, so labeling exactly the parameters of interest is the
  simplest way to state the set.

- width:

  The desired full confidence interval width for each parameter of
  interest: a single value applied to every parameter, or a named
  numeric vector with one entry per parameter label. An unnamed vector
  of several widths is not accepted, so a width can never silently
  attach to the wrong parameter.

- conf_level:

  Nominal confidence level of each interval (default 0.95). A numeric
  level must be greater than 0 and less than 1.

- assurance:

  The desired probability that a single study yields confidence
  intervals no wider than desired for every parameter of interest
  simultaneously (a value in \[0.5, 1)), or `NULL` (the default) to plan
  against the expected widths instead; see Details.

- specified_N:

  Total sample size *N*; if supplied, the realized interval widths at
  that *N* are summarized rather than a sample size planned.

- G:

  The number of data sets generated and fitted successfully at each
  sample size the search tries (default 1000). A data set whose fit
  fails is replaced, up to `20*G` attempts in all at that sample size.
  The simulation error of each estimated proportion is about
  \\\sqrt{p(1 - p)/G}\\; raise `G` for a sharper answer.

- seed:

  Optional integer seed for reproducibility. The default `NULL` uses the
  current state of the random number generator; a supplied seed is set
  internally and the prior state restored on exit.

- ...:

  Additional arguments passed to
  [`sem`](https://rdrr.io/pkg/lavaan/man/sem.html), both when the
  population values are resolved and for every Monte Carlo fit (for
  example `std.lv = TRUE` or `missing = "listwise"`). A robust estimator
  such as `"MLM"` cannot be used here: the same arguments reach the
  setup fit, which is always from summary statistics, and lavaan refuses
  a robust estimator there. The Monte Carlo data are multivariate normal
  by construction, so a robust estimator would buy nothing. Every name
  given here must be an argument or an option of lavaan (see
  [`lavOptions`](https://rdrr.io/pkg/lavaan/man/lavOptions.html)); any
  other name, and any argument without a name, is refused before a model
  is fitted, with a condition of class `dmar_argument_invalid` that
  gives the name as it was typed

## Value

A `data.frame` (a
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md))
with `term` and `value` columns: the `necessary_N` (or supplied
`specified_N`), the `composite_assurance` (the proportion of
replications in which every interval was simultaneously within its
desired width, reported under both criteria), then for each parameter
its `mean_width_<label>`, its marginal `pct_ci_less_width_<label>`
proportion, its `width_<label>`, and its purported `true_<label>` value
under the analysis model, followed by `conf_level`, the requested
`replications`, the `converged_replications` the summary is based on,
and, when supplied, the `assurance`.

In the fitted table, the character `result_id` column identifies the
fitted result for each row.

## Details

AIPE planning for a single targeted SEM parameter is available in closed
form (Lai & Kelley, 2011;
[`ss_aipe_sem_path`](https://yelleknek.github.io/DMAR/reference/ss_aipe_sem_path.md)),
but most studies estimate several effects and report all of them; a
design is only as informative as its widest interval of interest. This
function plans for the set by a priori Monte Carlo simulation (Muthén &
Muthén, 2002; Maxwell, Kelley, & Rausch, 2008): for a candidate *N*, `G`
data sets are drawn from the multivariate normal population with
covariance matrix `true_cov_matrix`, the analysis model is fit to each,
and each parameter's Wald confidence interval width, twice \\z\_{1 -
\alpha/2}\\ times its standard error, is recorded. Because the estimates
share one fitted model, the widths are dependent; the simulation
reflects that dependence exactly, at the stated *N*, with no asymptotic
shortcut.

Two planning criteria are available. With `assurance = NULL` the
necessary sample size is the smallest *N* at which the mean simulated
width of every parameter's interval is at or below its desired width,
the expected-width criterion of the AIPE framework applied to each
member of the set. Widths vary from sample to sample around their means,
so each interval separately lands at or below its desired width in
roughly half of the realizations. That is a statement about one interval
at a time, not about the set: the probability that *every* interval is
narrow enough at once falls well below one half as soon as more than one
parameter binds, and falls further the more parameters are targeted and
the more weakly their widths move together. Planning the whole set to a
stated probability is exactly what `assurance` is for. Supplying
`assurance` plans against the joint event instead: the smallest *N* at
which the proportion of replications where every interval is
simultaneously within its desired width reaches the assurance. The joint
event is contained in each marginal event, so its probability is at most
the smallest per-parameter proportion, and the
`pct_ci_less_width_<label>` rows show which parameter binds the design.

When `specified_N` is `NULL` the search starts at the largest of the
per-parameter closed-form sample sizes (the no-assurance approximation
[`ss_aipe_sem_path`](https://yelleknek.github.io/DMAR/reference/ss_aipe_sem_path.md)
uses, computed from the asymptotic variances before any simulation),
brackets the crossing geometrically, and bisects to adjacent integers,
each candidate evaluated with its own `G` replications. A planning call
therefore fits the analysis model several thousand times at the default
`G`, and even at the smallest admissible `G` the search runs for several
seconds, so the example below evaluates a stated `specified_N`, which is
the cheap half of the method. A planning call is the same call with
`specified_N` left out: supplying `assurance` plans against the joint
event, and leaving `assurance` out as well plans against the expected
widths; either way the first row of the result is `necessary_N` rather
than `specified_N`. The vignette
[`vignette("composite_sem_planning", package = "DMAR")`](https://yelleknek.github.io/DMAR/articles/composite_sem_planning.md)
works through both planning calls for a mediation model and a latent
growth curve model, with reference values computed at `G = 10000`.

Each reported proportion carries a simulation standard error of about
\\\sqrt{p(1 - p)/G}\\, and the necessary sample size inherits that
uncertainty; raising `G` narrows it, and reporting the seed makes a plan
reproducible.

## Note

A replication whose fit does not converge, or converges without a usable
standard error for some parameter of interest, is discarded and fresh
data are drawn, up to `20 * G` attempts per evaluated sample size; the
reported summaries condition on convergence. A replication whose
likelihood has no maximum (an error variance running off below zero
while the likelihood is flat or still rising; see
[`fa_bifactor`](https://yelleknek.github.io/DMAR/reference/fa_bifactor.md)),
which lavaan reports as converged where its optimizer stopped, is
discarded the same way, and an analysis model with no maximum at the
population moments stops the function with an error of class
`dmar_no_maximum` that prints the lavaan code of that fit. When fewer
than `G` replications converge within the cap, a single warning is
issued and the summary is based on the converged replications (their
count is the `converged_replications` row).

Because the planner itself is a Monte Carlo study, it has no separate
`_sensitivity` sibling; to study misspecification of the population
values, rerun the planner with the alternative `true_cov_matrix` or
`true_model` values under consideration and compare the plans.

## References

Lai, K., & Kelley, K. (2011). Accuracy in parameter estimation for
targeted effects in structural equation modeling: Sample size planning
for narrow confidence intervals. *Psychological Methods, 16*(2),
127–148. [doi:10.1037/a0021764](https://doi.org/10.1037/a0021764)

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge.

Maxwell, S. E., Kelley, K., & Rausch, J. R. (2008). Sample size planning
for statistical power and accuracy in parameter estimation. *Annual
Review of Psychology, 59*, 537–563.
[doi:10.1146/annurev.psych.59.103006.093735](https://doi.org/10.1146/annurev.psych.59.103006.093735)

Muthén, L. K., & Muthén, B. O. (2002). How to use a Monte Carlo study to
decide on sample size and determine power. *Structural Equation
Modeling, 9*(4), 599–620.
[doi:10.1207/S15328007SEM0904_8](https://doi.org/10.1207/S15328007SEM0904_8)

Rosseel, Y. (2012). lavaan: An R package for structural equation
modeling. *Journal of Statistical Software, 48*(2), 1–36.
[doi:10.18637/jss.v048.i02](https://doi.org/10.18637/jss.v048.i02)

## See also

[`ss_power_composite_sem`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_sem.md)
for the same set of parameters planned for joint statistical
significance;
[`cov_sem`](https://yelleknek.github.io/DMAR/reference/cov_sem.md) for
deriving `true_cov_matrix` from a fully fixed population model;
[`ss_aipe_sem_path`](https://yelleknek.github.io/DMAR/reference/ss_aipe_sem_path.md)
and
[`ss_aipe_sem_path_sensitivity`](https://yelleknek.github.io/DMAR/reference/ss_aipe_sem_path_sensitivity.md)
for a single targeted path.

Other AIPE sample size planning:
[`ss_aipe_c_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_c_sensitivity.md),
[`ss_aipe_cliff_delta()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cliff_delta.md),
[`ss_aipe_cliff_delta_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cliff_delta_sensitivity.md),
[`ss_aipe_crossed()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_crossed.md),
[`ss_aipe_crossed_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_crossed_sensitivity.md),
[`ss_aipe_cv_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_cv_sensitivity.md),
[`ss_aipe_equivalence_r()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_r.md),
[`ss_aipe_equivalence_r_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_r_sensitivity.md),
[`ss_aipe_equivalence_smd()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_smd.md),
[`ss_aipe_equivalence_smd_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_equivalence_smd_sensitivity.md),
[`ss_aipe_icc()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_icc.md),
[`ss_aipe_icc_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_icc_sensitivity.md),
[`ss_aipe_indirect_effect()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_indirect_effect.md),
[`ss_aipe_indirect_effect_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_indirect_effect_sensitivity.md),
[`ss_aipe_mean()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_mean.md),
[`ss_aipe_mean_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_mean_sensitivity.md),
[`ss_aipe_mixed_effects_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_mixed_effects_sensitivity.md),
[`ss_aipe_omega_squared()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_omega_squared.md),
[`ss_aipe_omega_squared_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_omega_squared_sensitivity.md),
[`ss_aipe_partial_r()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_partial_r.md),
[`ss_aipe_partial_r_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_partial_r_sensitivity.md),
[`ss_aipe_pcm_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_pcm_sensitivity.md),
[`ss_aipe_r()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_r.md),
[`ss_aipe_r_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_r_sensitivity.md),
[`ss_aipe_reliability_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_reliability_sensitivity.md),
[`ss_aipe_rmsea_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_rmsea_sensitivity.md),
[`ss_aipe_semipartial_r()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_semipartial_r.md),
[`ss_aipe_semipartial_r_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_semipartial_r_sensitivity.md),
[`ss_aipe_two_phase()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_two_phase.md),
[`ss_aipe_two_phase_cost()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_two_phase_cost.md),
[`ss_aipe_two_phase_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_two_phase_sensitivity.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# A mediation model whose research questions concern the magnitudes of
# both individual paths and the indirect effect. The population model
# fixes every parameter to its purported population value.
true_model <- "
  f1 =~ 1*y1 + 0.8*y2 + 0.8*y3
  f2 =~ 1*y4 + 0.8*y5 + 0.8*y6
  f3 =~ 1*y7 + 0.8*y8 + 0.8*y9
  f2 ~ 0.4*f1
  f3 ~ 0.5*f2 + 0.2*f1
  f1 ~~ 1*f1
  f2 ~~ 0.84*f2
  f3 ~~ 0.7*f3
  y1 ~~ 0.5*y1; y2 ~~ 0.5*y2; y3 ~~ 0.5*y3
  y4 ~~ 0.5*y4; y5 ~~ 0.5*y5; y6 ~~ 0.5*y6
  y7 ~~ 0.5*y7; y8 ~~ 0.5*y8; y9 ~~ 0.5*y9
"

# The analysis model labels the two paths and defines the indirect
# effect; all three make up the set of interest.
analysis_model <- "
  f1 =~ y1 + y2 + y3
  f2 =~ y4 + y5 + y6
  f3 =~ y7 + y8 + y9
  f2 ~ a*f1
  f3 ~ b*f2 + cp*f1
  ab := a*b
"

# Realized interval widths at N = 200, with the indirect effect held to a
# narrower interval than the paths through a named vector of widths. Each
# interval lands within its desired width in most of the replications, yet
# all three do so together in far fewer of them: that joint proportion,
# reported as composite_assurance, is what a design of this kind has to be
# planned against. G = 10 keeps the example quick; a reported plan
# deserves the default G = 1000 or more.
ss_aipe_composite_sem(
  model = analysis_model, true_model = true_model,
  parameters = c("a", "b", "ab"),
  width = c(a = 0.35, b = 0.40, ab = 0.25),
  specified_N = 200, G = 10, seed = 113
)
#>  term                   value
#>  specified_N            200  
#>  composite_assurance    0.100
#>  mean_width_a           0.336
#>  mean_width_b           0.384
#>  mean_width_ab          0.212
#>  pct_ci_less_width_a    0.500
#>  pct_ci_less_width_b    0.600
#>  pct_ci_less_width_ab   0.900
#>  width_a                0.350
#>  width_b                0.400
#>  width_ab               0.250
#>  true_a                 0.400
#>  true_b                 0.500
#>  true_ab                0.200
#>  conf_level             0.950
#>  replications           10   
#>  converged_replications 10   
#> 
#> Confidence level: 95%
```
