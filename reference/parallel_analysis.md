# Parallel Analysis of Common-Factor Eigenvalues

Compares factor-analytic eigenvalues with independently generated null
references. Each correlation matrix is reduced by replacing its diagonal
with one-factor ML communalities or squared multiple correlations. These
eigenvalues describe common factors. The reference percentile is a null
threshold; it is not a sampling confidence interval for an observed
eigenvalue or a confidence statement about a factor count.

## Usage

``` r
parallel_analysis(
  data = NULL,
  S = NULL,
  N = NULL,
  items = NULL,
  missing = "fiml",
  ordered = NULL,
  reference = c("normal", "resample", "both"),
  G = 1000L,
  percentile = 0.95,
  conf_level = 0.95,
  seed = NULL,
  progress = NULL,
  aux = NULL,
  communality = "ml"
)
```

## Arguments

- data:

  Numeric raw observations, with `items` selecting columns. Supply
  exactly one of `data` or `S`.

- S:

  Named positive definite covariance matrix, with `N`. Available only
  for a normal-reference analysis of continuous items.

- N:

  Reference sample size for covariance input. For raw incomplete data it
  may be supplied as an explicit benchmark. With complete data the
  default is the number of cases; with FIML it is the complete-case
  count, and the output explicitly identifies this benchmark.

- items:

  The items to analyze, by name: columns of `data`, or rows and columns
  of `S`, which is then reduced to them, in the order given; only the
  reduced matrix need be finite and positive definite. `NULL`, the
  default, analyzes every column of `data` or of `S`. Names that cannot
  be read as at least three distinct items are refused with an error of
  class `dmar_items_invalid` (see
  [`dmar_metadata`](https://yelleknek.github.io/DMAR/reference/dmar_metadata.md)).

- missing:

  `"fiml"` (default), `"ml"`, `"listwise"`, or `"pairwise"`. Continuous
  FIML obtains the unrestricted correlation matrix from
  [`cov_fiml`](https://yelleknek.github.io/DMAR/reference/cov_fiml.md).
  Ordered items follow the rule of
  [`fa_exploratory`](https://yelleknek.github.io/DMAR/reference/fa_exploratory.md)
  and
  [`factor_count`](https://yelleknek.github.io/DMAR/reference/factor_count.md):
  with no value missing, leaving `missing` out analyzes the items as
  they stand (listwise deletion with nothing to delete, recorded as
  `"listwise"`); with a value missing, the choice of `"pairwise"` or
  `"listwise"` is the user's, and leaving `missing` out is refused;
  giving `"fiml"` or `"ml"` for ordered items is refused whether or not
  a value is missing. Each refusal has class `dmar_argument_invalid`, as
  in those functions, and comes before anything is computed.

- ordered:

  `NULL`, `TRUE`, or names of ordered items. The current ordered
  interface requires all analysis items to be ordered.

- reference:

  `"normal"` (default) generates independent normal responses. With
  ordered items these are categorized using the observed univariate
  category probabilities, then polychoric correlations are estimated.
  `"resample"` samples each item's observed responses independently with
  replacement, preserving its empirical marginal distribution in
  expectation; ordered correlations remain polychoric. With raw data,
  `"both"` returns a named list with the normal and resampling analyses.
  Both use the same observed item matrix and its selected communality
  reduction. With a supplied seed each reference reproduces its separate
  call.

- G:

  Number of independent reference datasets, a single whole number,
  default 1000. The fewest accepted depends on `percentile`: the
  reference quantile is reported only when at least 10 reference
  datasets lie beyond it and never from fewer than 100, which takes 200
  at the default 95th percentile, 1000 at the 99th, and 100 at the 90th
  or at the median. A smaller `G` is refused before anything is computed
  (class `dmar_count_invalid`); see *Details* and
  [`dmar_bootstrap`](https://yelleknek.github.io/DMAR/reference/dmar_bootstrap.md).

- percentile:

  Null reference percentile, default 0.95.

- conf_level:

  Nominal confidence level for Monte Carlo uncertainty in the reference
  percentile, default 0.95. This is not observed-data sampling
  uncertainty. A numeric level must be greater than 0 and less than 1.

- seed:

  Optional seed, default `NULL`. A supplied seed restores the caller's
  random stream on exit.

- progress:

  Optional function `progress(done, total)`, called after each attempted
  reference data set, including failed fits. The total is `G`. Returning
  exactly `FALSE` cancels with a `dmar_bootstrap_cancelled` error
  carrying both counts. A callback error raises `dmar_progress_error`
  with these counts and the callback's condition as `parent`.

- aux:

  Optional continuous auxiliary columns for the unrestricted
  full-information covariance estimate. Reference samples represent
  independent complete items at the chosen benchmark N. Their null
  quantiles express Monte Carlo uncertainty conditional on this basis.

- communality:

  Reduction applied to both observed and reference correlation matrices.
  `"ml"` (default) uses communalities from a one-factor maximum
  likelihood fit. `"smc"` uses the squared multiple correlation of each
  item with all other items.

## Value

A [`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
with ranks, observed `estimate`, `reference_quantile`, `reference_mean`,
`reference_quantile_ci_lower`, `reference_quantile_ci_upper` (the Monte
Carlo confidence limits for the reference quantile), and
`exceeds_reference`. Attributes retain `suggested_factors`,
`reference_draws`, `counts`, `observed_boundary`, `method`, and an
explicit `analysis_note`, with the counts every result of the package
that ran replications carries: `G`, `G_used`, `n_dropped`, `G_required`,
and `bootstrap_status` (see
[`dmar_bootstrap`](https://yelleknek.github.io/DMAR/reference/dmar_bootstrap.md)).
Observed sampling confidence limits are unavailable and are not inferred
from the null distribution.

In the fitted table, the character `result_id` column identifies the
fitted result for each row.

## Details

The ML reduction uses
[`stats::factanal()`](https://rdrr.io/r/stats/factanal.html) with a
lower uniqueness bound of 0.005. Defined boundary fits are retained and
counted. For SMC, item j has communality \\1 - 1/(R^{-1})\_{jj}\\ for
correlation matrix R. This is the initial common-factor reduction used
in the PA-PAF procedure of Lim and Jahng (2019). It requires a
numerically invertible positive definite matrix. A singular observed
matrix is refused and a singular reference draw is counted as failed.
Each reduction defines a distinct retention rule and can yield a
different suggested count.

**Reference datasets.** The threshold of each rank is the `percentile`
quantile of the eigenvalues of the `G` reference datasets, so it is
located by the reference datasets that lie beyond it. The function runs
only when `G` puts at least 10 of them beyond the quantile, and never
with fewer than 100 (200 at the 95th percentile). A reference dataset
whose fit fails is dropped and counted, never replaced. The count is
held to the number requested. Thresholds and a factor count are reported
only when no more than half of the attempted reference datasets failed;
otherwise they are `NA`, the observed eigenvalues are returned, and the
warning has class `dmar_bootstrap_insufficient`. When some failed and
the thresholds were formed the warning has class
`dmar_bootstrap_replications_dropped`. The result records `G`, `G_used`,
`n_dropped`, `G_required`, and `bootstrap_status` as attributes beside
the fuller `counts` list. `options(dmar.bootstrap_exploratory = TRUE)`
lets a smaller `G` (2 or more) run for a first look or a demonstration;
every such call gives a warning of class `dmar_bootstrap_exploratory`
and the line under the table says so. These rules limit the error of
drawing a finite number of reference datasets; they are not a coverage
guarantee.

The suggested factor count is the number of consecutive ranks, starting
at one, whose observed eigenvalues exceed their reference thresholds. It
is evidence to combine with theory, model fit, and interpretability.
Selection itself has no confidence interval here. Monte Carlo limits for
the reference quantile use binomial order-statistic bounds; the quantile
estimate uses R's type 7 interpolation. When reference fits fail, these
quantities describe the null distribution conditional on returning a
defined fit. Discarding failures can select a different distribution;
the half-return rule does not repair that selection or establish the
intended unconditional null quantile.

An incomplete-data FIML correlation matrix uses all observed values,
whereas the complete-case reference size is only an explicitly labeled
benchmark. It is not an effective sample size and is not guaranteed to
be conservative. These references do not reproduce a study's missingness
mechanism. They do not establish general MAR calibration. If fewer than
three complete cases remain, choose a justified reference `N` explicitly
rather than silently substituting the total sample size.

Lim and Jahng (2019) recommend comparing interpretable solutions within
one factor of the suggested count. Weak loadings and correlated factors
can produce a count that is too small. In ordinal-data simulations, the
relative accuracy of the mean and upper-percentile references depended
on the generating model (Garrido et al., 2013). Compare the observed
eigenvalues with `reference_mean` to examine that alternative. For
either reference, count consecutive exceedances starting at the first
eigenvalue. The reported suggestion uses the requested percentile.

## References

Garrido, L. E., Abad, F. J., & Ponsoda, V. (2013). A new look at Horn's
parallel analysis with ordinal variables. *Psychological Methods, 18*,
454–474. [doi:10.1037/a0030005](https://doi.org/10.1037/a0030005)

Lim, S., & Jahng, S. (2019). Determining the number of factors using
parallel analysis and its recent variants. *Psychological Methods, 24*,
452–467. [doi:10.1037/met0000230](https://doi.org/10.1037/met0000230)

Horn, J. L. (1965). A rationale and test for the number of factors in
factor analysis. *Psychometrika, 30*, 179–185.
[doi:10.1007/BF02289447](https://doi.org/10.1007/BF02289447)

## See also

Other multivariate and latent variable methods:
[`average_variance_extracted()`](https://yelleknek.github.io/DMAR/reference/average_variance_extracted.md),
[`bifactor_indices()`](https://yelleknek.github.io/DMAR/reference/bifactor_indices.md),
[`cfa_1()`](https://yelleknek.github.io/DMAR/reference/cfa_1.md),
[`cfa_2()`](https://yelleknek.github.io/DMAR/reference/cfa_2.md),
[`ci_bifactor_indices()`](https://yelleknek.github.io/DMAR/reference/ci_bifactor_indices.md),
[`ci_eigenvalue()`](https://yelleknek.github.io/DMAR/reference/ci_eigenvalue.md),
[`common_method_adjusted_r()`](https://yelleknek.github.io/DMAR/reference/common_method_adjusted_r.md),
[`common_method_marker()`](https://yelleknek.github.io/DMAR/reference/common_method_marker.md),
[`common_method_single_factor()`](https://yelleknek.github.io/DMAR/reference/common_method_single_factor.md),
[`compare_sem()`](https://yelleknek.github.io/DMAR/reference/compare_sem.md),
[`cov_sem()`](https://yelleknek.github.io/DMAR/reference/cov_sem.md),
[`dmacs()`](https://yelleknek.github.io/DMAR/reference/dmacs.md),
[`ecvi()`](https://yelleknek.github.io/DMAR/reference/ecvi.md),
[`equivalence_rmsea()`](https://yelleknek.github.io/DMAR/reference/equivalence_rmsea.md),
[`fa_bifactor()`](https://yelleknek.github.io/DMAR/reference/fa_bifactor.md),
[`fa_compare_loadings()`](https://yelleknek.github.io/DMAR/reference/fa_compare_loadings.md),
[`fa_confirmatory()`](https://yelleknek.github.io/DMAR/reference/fa_confirmatory.md),
[`fa_exploratory()`](https://yelleknek.github.io/DMAR/reference/fa_exploratory.md),
[`fa_second_order()`](https://yelleknek.github.io/DMAR/reference/fa_second_order.md),
[`factor_congruence()`](https://yelleknek.github.io/DMAR/reference/factor_congruence.md),
[`factor_count()`](https://yelleknek.github.io/DMAR/reference/factor_count.md),
[`factor_scores()`](https://yelleknek.github.io/DMAR/reference/factor_scores.md),
[`htmt()`](https://yelleknek.github.io/DMAR/reference/htmt.md),
[`irt_grm()`](https://yelleknek.github.io/DMAR/reference/irt_grm.md),
[`irt_information()`](https://yelleknek.github.io/DMAR/reference/irt_information.md),
[`measurement_alignment()`](https://yelleknek.github.io/DMAR/reference/measurement_alignment.md),
[`measurement_invariance()`](https://yelleknek.github.io/DMAR/reference/measurement_invariance.md),
[`procrustes_phi()`](https://yelleknek.github.io/DMAR/reference/procrustes_phi.md),
[`sem_exact_fit_bootstrap()`](https://yelleknek.github.io/DMAR/reference/sem_exact_fit_bootstrap.md),
[`sem_fiml_information()`](https://yelleknek.github.io/DMAR/reference/sem_fiml_information.md),
[`sem_fit_measures()`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md),
[`sem_information_criteria()`](https://yelleknek.github.io/DMAR/reference/sem_information_criteria.md),
[`sem_residual_fit()`](https://yelleknek.github.io/DMAR/reference/sem_residual_fit.md),
[`sem_sam()`](https://yelleknek.github.io/DMAR/reference/sem_sam.md),
[`simple_structure()`](https://yelleknek.github.io/DMAR/reference/simple_structure.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
set.seed(113)
items <- c(
  "t1_visual_perception", "t2_cubes", "t4_lozenges",
  "t6_paragraph_comprehension", "t7_sentence", "t9_word_meaning"
)
# G = 200 is the fewest reference data sets the 95th percentile is
# reported from and keeps the example quick; the default is G = 1000.
parallel_analysis(holzinger_swineford, items = items, G = 200, seed = 113,
                  communality = "smc")
#>  term   rank estimate reference_quantile reference_mean
#>  rank_1 1    2.382    0.323              0.214         
#>  rank_2 2    0.686    0.176              0.117         
#>  rank_3 3    -0.062   0.084              0.040         
#>  rank_4 4    -0.105   0.014              -0.022        
#>  rank_5 5    -0.139   -0.047             -0.087        
#>  rank_6 6    -0.205   -0.108             -0.162        
#>  reference_quantile_ci_lower reference_quantile_ci_upper exceeds_reference
#>  0.296                       0.353                        TRUE            
#>  0.165                       0.221                        TRUE            
#>  0.078                       0.103                       FALSE            
#>  0.010                       0.025                       FALSE            
#>  -0.055                      -0.038                      FALSE            
#>  -0.118                      -0.096                      FALSE            
#> 
#> Common-factor parallel analysis: squared multiple correlation communality reduction; normal reference; N = 301; 200 of 200 reference datasets usable. Reference percentile: 95%. Its Monte Carlo limits have nominal 95% coverage conditional on defined reference fits; discarded failures can select a different null distribution. They are not sampling CIs for the observed eigenvalues or the suggested factor count.
```
