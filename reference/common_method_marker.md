# Marker-Variable Adjustment for Common Method Variance

The marker-variable technique of Lindell and Whitney (2001) estimates
common method variance from the correlation of a *marker* variable that
is theoretically unrelated to at least one of the substantive variables:
any non-zero correlation it shows with that variable is attributed to
shared method, and that amount is partialed out of the substantive
correlations. When no a priori marker is available, the smallest
positive correlation among the substantive items is used as a proxy, the
common marker-free variant of the method. A correlation that remains
statistically significant after the adjustment, by the paper's *t* test
of the adjusted correlation with \\N - 3\\ degrees of freedom (their
Equation 5), is evidence that the relationship is not an artifact of
method variance. This function works from the correlation matrix alone
and does not take \\N\\;
[`common_method_adjusted_r`](https://yelleknek.github.io/DMAR/reference/common_method_adjusted_r.md)
takes \\N\\ and gives that test and a confidence interval for every
adjusted correlation, over one or more marker correlations.

## Usage

``` r
common_method_marker(R, marker_r = NULL)
```

## Arguments

- R:

  A correlation matrix among the substantive items.

- marker_r:

  The marker variable's (CMV) correlation. When `NULL` (default) the
  smallest positive off-diagonal correlation in `R` is used as the proxy
  marker.

## Value

A `data.frame` (class
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md))
with rows `marker_correlation`, `mean_abs_r_unadjusted`, and
`mean_abs_r_adjusted` in the `value` column. The full adjusted
correlation matrix is the `"adjusted"` attribute.

In the fitted table, the character `result_id` column identifies the
fitted result for each row.

## Details

Writing \\r_M\\ for the marker (or proxy) correlation, each substantive
correlation is adjusted as \\r^{A}\_{ij} = (r\_{ij} - r_M) / (1 - r_M)\\
(Lindell & Whitney, 2001, Equation 4). The CMV-adjusted correlation
matrix is returned as the `"adjusted"` attribute; the reported table
summarizes the marker correlation and the average absolute correlation
before and after adjustment.

The method presumes the variables are reflected so that their
intercorrelations are positive; a negative substantive correlation is
pushed further from zero by the adjustment rather than attenuated, so
reverse-code as needed before adjusting.

## References

Lindell, M. K., & Whitney, D. J. (2001). Accounting for common method
variance in cross-sectional research designs. *Journal of Applied
Psychology, 86*(1), 114–121.
[doi:10.1037/0021-9010.86.1.114](https://doi.org/10.1037/0021-9010.86.1.114)

## See also

[`common_method_adjusted_r`](https://yelleknek.github.io/DMAR/reference/common_method_adjusted_r.md)
for the test and interval of each adjusted correlation over a grid of
marker correlations;
[`common_method_single_factor`](https://yelleknek.github.io/DMAR/reference/common_method_single_factor.md)
for the single-factor screen.

Other multivariate and latent variable methods:
[`average_variance_extracted()`](https://yelleknek.github.io/DMAR/reference/average_variance_extracted.md),
[`bifactor_indices()`](https://yelleknek.github.io/DMAR/reference/bifactor_indices.md),
[`cfa_1()`](https://yelleknek.github.io/DMAR/reference/cfa_1.md),
[`cfa_2()`](https://yelleknek.github.io/DMAR/reference/cfa_2.md),
[`ci_bifactor_indices()`](https://yelleknek.github.io/DMAR/reference/ci_bifactor_indices.md),
[`ci_eigenvalue()`](https://yelleknek.github.io/DMAR/reference/ci_eigenvalue.md),
[`common_method_adjusted_r()`](https://yelleknek.github.io/DMAR/reference/common_method_adjusted_r.md),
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
[`sem_sam()`](https://yelleknek.github.io/DMAR/reference/sem_sam.md),
[`simple_structure()`](https://yelleknek.github.io/DMAR/reference/simple_structure.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
R <- matrix(c(1, 0.5, 0.4, 0.5, 1, 0.45, 0.4, 0.45, 1), 3, 3,
  dimnames = list(c("a", "b", "c"), c("a", "b", "c"))
)
res <- common_method_marker(R, marker_r = 0.10)
res
#>  term                  value
#>  marker_correlation    0.100
#>  mean_abs_r_unadjusted 0.450
#>  mean_abs_r_adjusted   0.389
attr(res, "adjusted")
#>           a         b         c
#> a 1.0000000 0.4444444 0.3333333
#> b 0.4444444 1.0000000 0.3888889
#> c 0.3333333 0.3888889 1.0000000
```
