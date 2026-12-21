# Compare Correlated, Bifactor and Second-Order Measurement Structures

Refit three measurement models on the same continuous indicators and
cases. The correlated model lets the facets covary. The bifactor model
has a general loading and an orthogonal specific loading on each item.
The second-order model explains facet correlations by a general factor.
Its Schmid–Leiman transformation implies proportional general and
specific loadings within each facet. With three first-order factors a
proper second-order model can reproduce their correlated solution. For
subsequent structural paths, lavaan supports local SAM for higher-order
blocks; orthogonal bifactor specifications can invoke its global SAM
route. See
[`sem_sam`](https://yelleknek.github.io/DMAR/reference/sem_sam.md) for
supported structures. The example requires the suggested package lavaan.

## Usage

``` r
compare_factor_structures(
  data,
  factors = NULL,
  general = "general",
  estimator = "ML",
  missing = "fiml",
  conf_level = 0.95,
  rmsea_conf_level = 0.9
)
```

## Arguments

- data:

  Raw continuous item data, or a fitted lavaan simple-structure
  correlated CFA. A fitted CFA supplies its indicator sets, raw cases,
  mean structure, estimator and missing-data method. Its log likelihood
  and degrees of freedom must be reproduced by the correlated refit.

- factors:

  Named list of at least three disjoint item sets with at least three
  indicators each. Omit for fitted-model input.

- general:

  The name of the general factor, `"general"` by default. It names the
  general factor's rows (`lambda_general_1`, `omega_H_general`).

- estimator:

  `"ML"` (default), maximum likelihood, or `"MLR"`, maximum likelihood
  with standard errors and a test statistic robust to nonnormality (raw
  data required). Ordered items are not available; see *Details*.

- missing:

  The missing data treatment for raw data: `"fiml"` (default; full
  information maximum likelihood, which uses every case with an observed
  item; lavaan's name `"ml"` is accepted) or `"listwise"`. The default
  is resolved as in
  [`fa_confirmatory`](https://yelleknek.github.io/DMAR/reference/fa_confirmatory.md):
  with `se = "robust.sem"` or a test statistic FIML cannot compute, the
  items are fit as they stand when no item value is missing, and
  otherwise the call stops and names the option to choose. Ignored with
  `S`.

- conf_level:

  Nominal confidence level of the intervals for the parameters and the
  indices. Defaults to 0.95. It does not reach the RMSEA interval, whose
  level is `rmsea_conf_level`. A numeric level must be greater than 0
  and less than 1.

- rmsea_conf_level:

  Nominal confidence level of the RMSEA interval of the fit rows, which
  the `rmsea_ci_level` row records. Defaults to 0.90, the conventional
  level, whose limits decide the tests of close and not close fit at .05
  (see
  [`sem_fit_measures`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md));
  `rmsea_conf_level = 0.95` gives a 95 percent interval. It sets the
  level in the table DMAR returns and in its `glance()`;
  `output = "summary"` returns the lavaan summary, which shows lavaan's
  90 percent interval whatever this argument is.

## Value

A [`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
with one row per model, its fit, general omega hierarchical, ECV and PUC
where applicable. The `indices` attribute gives the general and specific
indices with their intervals. `models` holds the full successful
parameter tables including the second-order Schmid–Leiman matrix, and
`conditions` the captured warnings and errors. The diagnostic names a
negative error variance and its facet. A failed model keeps its place in
the comparison. A collapsed specific factor with zero common variance
cannot support an interpretation of its specific score. Hierarchical
omega measures general-factor saturation of a sum score. Robust omega
uses a different estimation procedure.

## See also

[`fa_confirmatory`](https://yelleknek.github.io/DMAR/reference/fa_confirmatory.md),
[`fa_bifactor`](https://yelleknek.github.io/DMAR/reference/fa_bifactor.md),
[`fa_second_order`](https://yelleknek.github.io/DMAR/reference/fa_second_order.md)

## Examples

``` r
sets <- list(
  visual = paste0("x", 1:3), textual = paste0("x", 4:6),
  speed = paste0("x", 7:9)
)
compare_factor_structures(lavaan::HolzingerSwineford1939, sets)
#>  model        status    chi_square df p_value  cfi   tli   rmsea srmr  AIC     
#>  correlated   proper    85.306     24 < 0.0001 0.931 0.896 0.092 0.065 7535.490
#>  bifactor     anomalous 34.880     18 0.0098   0.981 0.962 0.056 0.047 7497.064
#>  second_order proper    85.306     24 < 0.0001 0.931 0.896 0.092 0.065 7535.490
#>  BIC      logLik    omega_h ecv   puc  
#>  7646.703 -3737.745 <NA>    <NA>  <NA> 
#>  7630.520 -3712.532 0.551   0.344 0.750
#>  7646.703 -3737.745 0.554   0.399 0.750
#>  diagnostic                                                        
#>  <NA>                                                              
#>  Item x1 in facet visual has a negative residual variance (-1.141).
#>  <NA>                                                              
```
