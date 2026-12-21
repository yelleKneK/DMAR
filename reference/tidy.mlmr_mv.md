# A Multivariate FIML Regression Fit

Broom-style `tidy()` and `glance()` for
[`mlmr_mv`](https://yelleknek.github.io/DMAR/reference/mlmr_mv.md) fits.
`tidy()` returns one row per coefficient per outcome with the columns
listed below. The leading `response` column identifies the outcome.
`glance()` returns a one-row model-level summary with the per-outcome
\\R^2\\ averaged and the number of responses reported.

## Usage

``` r
# S3 method for class 'mlmr_mv'
tidy(x, conf_int = FALSE, conf_level = NULL, standardized = FALSE, ...)

# S3 method for class 'mlmr_mv'
glance(x, ...)
```

## Arguments

- x:

  An `mlmr_mv` fit.

- conf_int:

  Logical: include `ci_lower` / `ci_upper`, with their `conf_level`,
  `ci_method`, and `result_id`?

- conf_level:

  When intervals are requested, an omitted level returns the stored
  intervals. An explicit level must equal the fitted level. A numeric
  level must be greater than 0 and less than 1.

- standardized:

  Logical: include `std_estimate`?

- ...:

  Unused.

## Value

For `tidy.mlmr_mv`, a `data.frame` with columns `response`, `term`,
`estimate`, `se`, `statistic`, `p_value`, `wald_df` (the degrees of
freedom of the *t* reference of the row's statistic and *p*-value, `Inf`
for the normal reference), and optionally `ci_lower`, `ci_upper`,
`std_estimate`. For `glance.mlmr_mv`, a one-row `data.frame` with `R2`
(mean across outcomes), `df`, `logLik`, `AIC`, `BIC`, `deviance`,
`nobs`, and `n_responses`.

With `conf_int = TRUE`, the coefficient table inherits from
`dmar_tidy_result`. Its character `result_id` column identifies the
fitted coefficient result for each row. The ordinary coefficient summary
from `conf_int = FALSE` omits that column. See
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md) for
fitted-result identifiers.

## See also

[`mlmr_mv`](https://yelleknek.github.io/DMAR/reference/mlmr_mv.md);
[`mlmr`](https://yelleknek.github.io/DMAR/reference/mlmr.md) for the
univariate methods these mirror.

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
fit <- mlmr_mv(
  cbind(t6_paragraph_comprehension, t9_word_meaning) ~
    t5_general_information + t7_sentence,
  data = holzinger_swineford, ci_method = "wald"
)
generics::tidy(fit)
#>                     response                   term    estimate         se
#> 1 t6_paragraph_comprehension            (Intercept) -0.25416032 0.48953589
#> 2 t6_paragraph_comprehension t5_general_information  0.07653333 0.01521171
#> 3 t6_paragraph_comprehension            t7_sentence  0.36460353 0.03648510
#> 4            t9_word_meaning            (Intercept) -6.33775519 1.01314485
#> 5            t9_word_meaning t5_general_information  0.28446630 0.03148219
#> 6            t9_word_meaning            t7_sentence  0.58114334 0.07550966
#>    statistic      p_value wald_df
#> 1 -0.5191863 6.036308e-01     Inf
#> 2  5.0312126 4.873874e-07     Inf
#> 3  9.9932174 1.631969e-23     Inf
#> 4 -6.2555272 3.961753e-10     Inf
#> 5  9.0357848 1.628298e-19     Inf
#> 6  7.6962777 1.400872e-14     Inf
```
