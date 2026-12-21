# Likelihood-Ratio Comparison of Covariance Structures

Fits a long-format within-subjects regression under a menu of
variance-covariance structures, from independence through the
unstructured form, and returns a comparison table of log-likelihood,
AIC, BIC, and pairwise likelihood-ratio tests against the most general
structure (UN). Wraps [`gls`](https://rdrr.io/pkg/nlme/man/gls.html).

## Usage

``` r
compare_cov_structures(
  data,
  outcome,
  subject,
  time,
  fixed_effects = NULL,
  structures = c("IND", "CS", "CSH", "AR1", "ARH1", "TOEP", "TOEPH", "UN")
)
```

## Arguments

- data:

  Long-format `data.frame` with one row per subject-by-condition
  observation.

- outcome:

  Character name of the response column.

- subject:

  Character name of the subject-id column.

- time:

  Character name of the time / within-subjects factor column.

- fixed_effects:

  Right-hand-side formula for the fixed effects (default: `~ time`).

- structures:

  Character vector of structures to fit. Any subset of
  `c("IND", "CS", "CSH", "AR1", "ARH1", "TOEP", "TOEPH", "UN")`
  (default: all eight). Matching is case insensitive, so lowercase
  aliases such as `"cs"`, `"ar1"`, `"csh"`, `"arh1"`, `"toep"`, and
  `"un"` are accepted and normalized to their canonical uppercase
  labels.

## Value

A fitted
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
with one row per structure. Columns: `structure`, `log_lik`, `AIC`,
`BIC`, `n_par`, `LRT_vs_UN_chisq`, `LRT_vs_UN_df`, `LRT_vs_UN_p`,
`fit_error` and `result_id`. For a failed fit, `fit_error` records the
error returned by [`nlme::gls()`](https://rdrr.io/pkg/nlme/man/gls.html)
and numeric fit statistics are missing. The printed table identifies the
failed structure and its cause. If UN fails or was omitted, there are no
reference likelihood-ratio tests. `tidy()` retains the comparison rows
and their diagnostics. `glance()` reports the numbers requested, fitted
and failed.

## Details

**Structures.** Every structure below is nested in UN, so the
likelihood-ratio test against UN is well defined for each.

- `IND`: independent observations within subject (`correlation = NULL`
  in `gls`). Provided as a baseline.

- `CS`: compound symmetry, a constant correlation and a single variance
  across time points:
  [`nlme::corCompSymm()`](https://rdrr.io/pkg/nlme/man/corCompSymm.html).

- `CSH`: heterogeneous compound symmetry, a constant correlation with a
  separate variance at each time point:
  [`nlme::corCompSymm()`](https://rdrr.io/pkg/nlme/man/corCompSymm.html)
  with [`nlme::varIdent()`](https://rdrr.io/pkg/nlme/man/varIdent.html).

- `AR1`: first-order autoregressive correlation with a single variance:
  [`nlme::corAR1()`](https://rdrr.io/pkg/nlme/man/corAR1.html).

- `ARH1`: heterogeneous first-order autoregressive correlation with a
  separate variance at each time point:
  [`nlme::corAR1()`](https://rdrr.io/pkg/nlme/man/corAR1.html) with
  [`nlme::varIdent()`](https://rdrr.io/pkg/nlme/man/varIdent.html).

- `TOEP`: Toeplitz (banded), a separate correlation at each lag with a
  single variance:
  [`nlme::corARMA()`](https://rdrr.io/pkg/nlme/man/corARMA.html) with
  autoregressive order one less than the number of time points and no
  moving-average term.

- `TOEPH`: heterogeneous Toeplitz, the Toeplitz correlation with a
  separate variance at each time point:
  [`nlme::corARMA()`](https://rdrr.io/pkg/nlme/man/corARMA.html) with
  [`nlme::varIdent()`](https://rdrr.io/pkg/nlme/man/varIdent.html).

- `UN`: unstructured, every variance and covariance free:
  [`nlme::corSymm()`](https://rdrr.io/pkg/nlme/man/corSymm.html) with
  [`nlme::varIdent()`](https://rdrr.io/pkg/nlme/man/varIdent.html).

**LRT.** Each restricted structure is compared against UN by the
likelihood-ratio test. Both fits are re-estimated under ML (not REML)
for the LRT, following `nlme` convention. The chi square statistic is
\\-2 (\log L\_{\mathrm{restricted}} - \log L\_{\mathrm{UN}})\\ on
degrees of freedom equal to the difference in parameter count.

**Caveats.** The likelihood-ratio test against UN is valid because each
listed structure is a restriction of UN. Two structures that are not
nested in each other (for example CS and AR(1)) should be compared by
AIC or BIC rather than by an LRT.

## References

Littell, R. C., Milliken, G. A., Stroup, W. W., Wolfinger, R. D., &
Schabenberger, O. (2006). *SAS for mixed models* (2nd ed.). SAS
Institute.

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge. (See Chapter 15.)

Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-effects models in S and
S-PLUS*. Springer.

## See also

[`gls`](https://rdrr.io/pkg/nlme/man/gls.html),
[`logLik`](https://rdrr.io/r/stats/logLik.html),
[`anova`](https://rdrr.io/r/stats/anova.html)

Other hypothesis tests:
[`adjusted_means()`](https://yelleknek.github.io/DMAR/reference/adjusted_means.md),
[`ancova()`](https://yelleknek.github.io/DMAR/reference/ancova.md),
[`anova_within()`](https://yelleknek.github.io/DMAR/reference/anova_within.md),
[`ci_dunnett()`](https://yelleknek.github.io/DMAR/reference/ci_dunnett.md),
[`ci_dunnett_t3()`](https://yelleknek.github.io/DMAR/reference/ci_dunnett_t3.md),
[`ci_games_howell()`](https://yelleknek.github.io/DMAR/reference/ci_games_howell.md),
[`ci_scheffe()`](https://yelleknek.github.io/DMAR/reference/ci_scheffe.md),
[`ci_tukey_kramer()`](https://yelleknek.github.io/DMAR/reference/ci_tukey_kramer.md),
[`contrast_test()`](https://yelleknek.github.io/DMAR/reference/contrast_test.md),
[`correlations_test()`](https://yelleknek.github.io/DMAR/reference/correlations_test.md),
[`dunn_test()`](https://yelleknek.github.io/DMAR/reference/dunn_test.md),
[`equivalence_proportion_paired()`](https://yelleknek.github.io/DMAR/reference/equivalence_proportion_paired.md),
[`equivalence_r()`](https://yelleknek.github.io/DMAR/reference/equivalence_r.md),
[`equivalence_rmsea()`](https://yelleknek.github.io/DMAR/reference/equivalence_rmsea.md),
[`equivalence_smd()`](https://yelleknek.github.io/DMAR/reference/equivalence_smd.md),
[`factorial_anova()`](https://yelleknek.github.io/DMAR/reference/factorial_anova.md),
[`manova_split_plot()`](https://yelleknek.github.io/DMAR/reference/manova_split_plot.md),
[`mauchly_test()`](https://yelleknek.github.io/DMAR/reference/mauchly_test.md),
[`mixed_anova()`](https://yelleknek.github.io/DMAR/reference/mixed_anova.md),
[`obrien_test()`](https://yelleknek.github.io/DMAR/reference/obrien_test.md),
[`pairwise_within()`](https://yelleknek.github.io/DMAR/reference/pairwise_within.md),
[`randomization_test()`](https://yelleknek.github.io/DMAR/reference/randomization_test.md),
[`randomization_test_paired()`](https://yelleknek.github.io/DMAR/reference/randomization_test_paired.md),
[`regions_of_significance()`](https://yelleknek.github.io/DMAR/reference/regions_of_significance.md),
[`simple_effects_AB()`](https://yelleknek.github.io/DMAR/reference/simple_effects_AB.md),
[`summary_t_test()`](https://yelleknek.github.io/DMAR/reference/summary_t_test.md),
[`welch_t()`](https://yelleknek.github.io/DMAR/reference/welch_t.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# Four repeated measures on each of 30 subjects.
set.seed(113)
n <- 30
k <- 4
subj <- factor(rep(1:n, each = k))
tm <- factor(rep(1:k, times = n))
y <- as.vector(t(matrix(rnorm(n*k), n, k) +
  rep(rnorm(n, 0, 1), each = k)))
d <- data.frame(y, subj, tm)

# All eight structures at once. Read the table by comparing AIC and BIC
# across rows, and use the likelihood-ratio test only for the nested
# comparison it reports, each structure against UN.
compare_cov_structures(d,
  outcome = "y", subject = "subj",
  time = "tm"
)
#>  structure log_lik  AIC     BIC     n_par LRT_vs_UN_chisq LRT_vs_UN_df
#>  IND       -198.653 407.306 421.243 5     9.753           9           
#>  CS        -198.639 409.278 426.003 6     9.725           8           
#>  CSH       -194.952 407.904 432.991 9     2.351           5           
#>  AR1       -198.516 409.033 425.758 6     9.480           8           
#>  ARH1      -194.799 407.597 432.685 9     2.044           5           
#>  TOEP      -198.450 412.900 435.200 8     9.347           6           
#>  TOEPH     -194.729 411.459 442.121 11    1.906           3           
#>  UN        -193.776 415.553 454.578 14    <NA>            <NA>        
#>  LRT_vs_UN_p fit_error
#>  0.3708      <NA>     
#>  0.2849      <NA>     
#>  0.7987      <NA>     
#>  0.3034      <NA>     
#>  0.8430      <NA>     
#>  0.1550      <NA>     
#>  0.5922      <NA>     
#>  <NA>        <NA>     

# A subset, requested with lowercase aliases (matching is case
# insensitive).
compare_cov_structures(d,
  outcome = "y", subject = "subj",
  time = "tm",
  structures = c("cs", "csh", "ar1", "arh1")
)
#>  structure log_lik  AIC     BIC     n_par LRT_vs_UN_chisq LRT_vs_UN_df
#>  CS        -198.639 409.278 426.003 6     <NA>            <NA>        
#>  CSH       -194.952 407.904 432.991 9     <NA>            <NA>        
#>  AR1       -198.516 409.033 425.758 6     <NA>            <NA>        
#>  ARH1      -194.799 407.597 432.685 9     <NA>            <NA>        
#>  LRT_vs_UN_p fit_error
#>  <NA>        <NA>     
#>  <NA>        <NA>     
#>  <NA>        <NA>     
#>  <NA>        <NA>     
#> 
#> Likelihood-ratio tests require the UN reference, which was not requested.
```
