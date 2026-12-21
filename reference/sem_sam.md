# Structural Relations Estimated After the Measurement Models

Fits local structural-after-measurement (SAM) models using
[`lavaan::sam()`](https://rdrr.io/pkg/lavaan/man/sam.html). Each
measurement block is estimated separately, and the structural relations
use a covariance matrix corrected for measurement error. Two-step
standard errors account for estimating the measurement parameters. This
offers an alternative to treating estimated factor scores as perfectly
measured observations. A latent SEM remains available when this
wrapper's narrower scope does not fit the study.

## Usage

``` r
sem_sam(
  model,
  data,
  estimator = "ML",
  conf_level = 0.95,
  gamma_unbiased = TRUE,
  missing = "complete"
)
```

## Arguments

- model:

  A single-group lavaan model string with at least two simple-structure
  factors, at least three distinct continuous indicators per first-order
  factor, and structural regressions or covariances. A second-order
  factor may have at least three separate first-order factors as
  indicators. Structural paths may involve those second-order factors,
  stand-alone factors and distinct observed criteria or covariates.
  Indicators cannot cross-load. Derived parameters, equality
  constraints, indicator residual covariances, feedback paths, and
  latent interactions are outside this interface's validated scope.

- data:

  Raw numeric observations on all model variables. The default requires
  complete observations. The optional FIML method uses every record with
  an observed indicator. An indicator of `model` that `data` lacks is
  refused with an error of class `dmar_items_invalid` (see
  [`dmar_metadata`](https://yelleknek.github.io/DMAR/reference/dmar_metadata.md)),
  as are columns of `data` that share a name.

- estimator:

  `"ML"` (default) with normal-theory `"twostep"` errors, or `"MLR"`
  with `"twostep.robust"` errors. Both use local ML mapping and the ML
  measurement estimators; the covariance assumptions for inference
  differ. Numerical optimization versus an analytic solution does not
  determine which SE is appropriate.

- conf_level:

  Nominal confidence level, default 0.95. A numeric level must be
  greater than 0 and less than 1.

- gamma_unbiased:

  Logical, default `TRUE`. For robust inference, use lavaan's
  finite-sample unbiased moment-covariance correction. `FALSE` uses the
  empirical moment covariance (HC0 convention).

- missing:

  Missing-data method, `"complete"` (default) or `"fiml"`. FIML is
  available under normal-theory ML for two or three disjoint first-order
  measurement blocks, with one latent outcome regressed on the remaining
  one or two factors. It requires observations linking the blocks.
  Observed structural variables, higher-order blocks and robust standard
  errors require the complete-data method.

## Value

A [`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
with parameter labels, `estimate`, `se`, `statistic`, `p_value`,
confidence limits, `conf_level`, and `stage`. Attributes retain the
`fit`, requested and actual `method`, and the covariance limitation.
`tidy()` retains the rows and `glance()` gives the method and sample
size. For FIML, `sample_counts` gives supplied, informative, complete
and empty records and the number with observations in every block. For
two blocks the original `both_blocks` count is retained. The
`block_counts` gives observed and complete counts per block, and
`rows_used` identifies the informative input rows.

In the fitted table, the character `result_id` column identifies the
fitted result for each row.

## Details

This interface supports unweighted, single-level continuous data. It
verifies the actual local mapping and two-step SE method after fitting
and refuses a substitution. These restrictions distinguish numerical
agreement with independent complete-data oracles from evidence for other
models or missing-data uncertainty calculations. Small or moderate
samples can benefit from separating measurement and structural
estimation (Rosseel & Loh, 2024), but SAM does not repair a misspecified
or unidentified measurement model.

A second-order measurement block with disjoint first-order indicator
sets uses local SAM. For an orthogonal bifactor (general and specific
factors on the same items), specify global SAM explicitly in
[`lavaan::sam()`](https://rdrr.io/pkg/lavaan/man/sam.html). In lavaan
0.7-3 the option `orthogonal = TRUE` can switch local SAM to global SAM.
Writing zero covariances in model syntax can leave the selected method
local. This interface detects overlapping items before fitting.

Under FIML the separate measurement blocks and the covariance
calculations for local SAM use the available data. Valid inference
requires the likelihood and the missing-at-random assumptions to be
appropriate for the fitted blocks. The returned counts distinguish any
information in a block from a record complete on that block. A case
observed on only one block supplies no observed cross-block product. At
N = 300 with two four-item blocks, whole-block and item-level
missingness, and 200 simulated data sets per mechanism, nominal 95 slope
intervals covered 94.5 stronger measurement design. With six-fold larger
item error variances, coverage fell to 86.0 points). In a three-block
design with 128 studies per condition, two predictors correlated .30,
three weak indicators per factor (loadings .45 to .525), and
within-block MAR at N = 200, 105 intervals were returned and 94 covered
the true path of .35. The corresponding counts under MCAR were 113 and
102. These rates depend on the design and measurement.

Observed structural variables are random variables analyzed in their
original units. Each enters through an identity measurement equation
with unit loading and zero error variance. This passes its sampling
covariance with the other variables to both estimation stages. The
representation adds no free measurement parameters and the returned
parameter table omits the internal identity equations.

Returned intervals concern individual, original-unit parameters. The
underlying fit's joint covariance matrix does not populate every
cross-stage covariance. Consequently this function refuses user-defined
parameters and does not report standardized structural intervals or
intervals for effects combining measurement and structural estimates.
The attached fit is retained for inspection with that limitation, not as
a complete covariance matrix for arbitrary delta-method calculations.

## References

Rosseel, Y., & Loh, W. W. (2024). A structural after measurement (SAM)
approach to structural equation modeling. *Psychological Methods,
29*(3), 561–588.
[doi:10.1037/met0000503](https://doi.org/10.1037/met0000503)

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
[`parallel_analysis()`](https://yelleknek.github.io/DMAR/reference/parallel_analysis.md),
[`procrustes_phi()`](https://yelleknek.github.io/DMAR/reference/procrustes_phi.md),
[`sem_exact_fit_bootstrap()`](https://yelleknek.github.io/DMAR/reference/sem_exact_fit_bootstrap.md),
[`sem_fiml_information()`](https://yelleknek.github.io/DMAR/reference/sem_fiml_information.md),
[`sem_fit_measures()`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md),
[`sem_information_criteria()`](https://yelleknek.github.io/DMAR/reference/sem_information_criteria.md),
[`sem_residual_fit()`](https://yelleknek.github.io/DMAR/reference/sem_residual_fit.md),
[`simple_structure()`](https://yelleknek.github.io/DMAR/reference/simple_structure.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
model <- base::paste0(
  "visual =~ t1_visual_perception + t2_cubes + t4_lozenges\n",
  "          verbal =~ t6_paragraph_comprehension + t7_sentence ",
  "+ t9_word_meaning\n",
  "          verbal ~ visual"
)
sem_sam(model, holzinger_swineford)
#>  term                                                    
#>  visual =~ t1_visual_perception                          
#>  visual =~ t2_cubes                                      
#>  visual =~ t4_lozenges                                   
#>  verbal =~ t6_paragraph_comprehension                    
#>  verbal =~ t7_sentence                                   
#>  verbal =~ t9_word_meaning                               
#>  verbal ~ visual                                         
#>  t1_visual_perception ~~ t1_visual_perception            
#>  t2_cubes ~~ t2_cubes                                    
#>  t4_lozenges ~~ t4_lozenges                              
#>  t6_paragraph_comprehension ~~ t6_paragraph_comprehension
#>  t7_sentence ~~ t7_sentence                              
#>  t9_word_meaning ~~ t9_word_meaning                      
#>  visual ~~ visual                                        
#>  verbal ~~ verbal                                        
#>  lhs                        op rhs                        estimate se   
#>  visual                     =~ t1_visual_perception       1.000    0.000
#>  visual                     =~ t2_cubes                   0.519    0.094
#>  visual                     =~ t4_lozenges                1.476    0.285
#>  verbal                     =~ t6_paragraph_comprehension 1.000    0.000
#>  verbal                     =~ t7_sentence                1.511    0.089
#>  verbal                     =~ t9_word_meaning            2.156    0.132
#>  verbal                     ~  visual                     0.264    0.058
#>  t1_visual_perception       ~~ t1_visual_perception       30.047   4.253
#>  t2_cubes                   ~~ t2_cubes                   17.039   1.674
#>  t4_lozenges                ~~ t4_lozenges                40.497   8.267
#>  t6_paragraph_comprehension ~~ t6_paragraph_comprehension 3.435    0.440
#>  t7_sentence                ~~ t7_sentence                6.658    0.946
#>  t9_word_meaning            ~~ t9_word_meaning            18.068   2.159
#>  visual                     ~~ visual                     18.854   4.688
#>  verbal                     ~~ verbal                     7.405    0.915
#>  statistic p_value  ci_lower ci_upper conf_level stage      
#>  <NA>      <NA>     1.000    1.000    0.950      measurement
#>  5.532     < 0.0001 0.335    0.702    0.950      measurement
#>  5.173     < 0.0001 0.917    2.036    0.950      measurement
#>  <NA>      <NA>     1.000    1.000    0.950      measurement
#>  16.906    < 0.0001 1.335    1.686    0.950      measurement
#>  16.391    < 0.0001 1.899    2.414    0.950      measurement
#>  4.560     < 0.0001 0.151    0.378    0.950      structural 
#>  7.064     < 0.0001 21.711   38.383   0.950      measurement
#>  10.177    < 0.0001 13.757   20.320   0.950      measurement
#>  4.899     < 0.0001 24.295   56.700   0.950      measurement
#>  7.805     < 0.0001 2.572    4.298    0.950      measurement
#>  7.038     < 0.0001 4.804    8.513    0.950      measurement
#>  8.367     < 0.0001 13.836   22.300   0.950      measurement
#>  4.021     < 0.0001 9.665    28.043   0.950      structural 
#>  8.089     < 0.0001 5.611    9.199    0.950      structural 
#> 
#> Confidence level: 95%
#> 
#> Local SAM: ML; SE: twostep; complete continuous data; gamma_unbiased = TRUE. Intervals concern individual original-unit parameters. Cross-stage covariance cells are incomplete; do not use the attached fit for arbitrary derived or standardized structural intervals.
```
