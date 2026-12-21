# Single-Common-Factor Screen for Common Method Variance

This function implements Harman's single-factor test, a screen for
common method variance: fit a one-factor model to all of the items by
maximum likelihood and inspect how much of their variance the common
factor accounts for. The rationale is that if a single method factor
dominated the responses, one common factor would capture a large share
of the variance. A factor accounting for more than half of the variance
is the customary red flag (Podsakoff, MacKenzie, Lee, & Podsakoff,
2003). The screen is coarse and cannot by itself rule method variance in
or out, since a dominant factor can reflect the constructs as well as
the method; the marker-variable and latent method factor approaches
estimate the method variance itself (see
[`common_method_marker`](https://yelleknek.github.io/DMAR/reference/common_method_marker.md)).

## Usage

``` r
common_method_single_factor(data = NULL, S = NULL, R = NULL)
```

## Arguments

- data:

  A `data.frame` or numeric matrix of item responses. Supply this, a
  covariance matrix `S`, or a correlation matrix `R` (exactly one).

- S:

  A symmetric covariance matrix among the items, when raw data are not
  available but the summary statistics a paper reports are. It is
  converted to a correlation matrix internally, so the test acts on the
  same scale-free quantity regardless of which input is supplied.

- R:

  A correlation matrix among the items, when raw data are not available.

## Value

A `data.frame` (class
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md))
with rows `variance_explained` (the proportion of total variance the
single common factor accounts for) and `n_items` in the `value` column.

In the fitted table, the character `result_id` column identifies the
fitted result for each row.

## Details

Harman's single-factor test (the proportion of variance explained by one
common factor) is related to but distinct from the marker-variable
technique. A *marker variable* (or common-method marker) is a variable
chosen to be theoretically unrelated to the substantive constructs under
study, so that any observed correlation between it and the substantive
items is attributable to shared method rather than to a true
relationship; it is used to estimate or partial out common method
variance (Lindell & Whitney, 2001). The single-factor test uses no such
marker, it asks only whether a single dimension dominates the item set,
so it can flag a strong common factor but cannot identify whether that
factor is method or substance.

The one-factor model is fit to the item correlation matrix by maximum
likelihood with [`factanal`](https://rdrr.io/r/stats/factanal.html), and
the statistic is the proportion of total variance the common factor
accounts for: the sum of the squared standardized loadings divided by
the number of items (equivalently, the mean communality). Much of the
applied literature computes the screen from the largest eigenvalue of
the correlation matrix, which describes the first principal component,
not a factor; the test is implemented factor analytically here, in the
psychometric tradition, because a principal component absorbs unique as
well as common variance and so overstates the share a common factor
accounts for. Correlations from raw data use pairwise-complete
observations. A supplied covariance matrix is first standardized to a
correlation matrix with [`cov2cor`](https://rdrr.io/r/stats/cor.html).
The one-factor model requires at least three items.

## References

Harman, H. H. (1976). *Modern factor analysis* (3rd ed.). University of
Chicago Press.

Lindell, M. K., & Whitney, D. J. (2001). Accounting for common method
variance in cross-sectional research designs. *Journal of Applied
Psychology, 86*(1), 114–121.
[doi:10.1037/0021-9010.86.1.114](https://doi.org/10.1037/0021-9010.86.1.114)

Podsakoff, P. M., MacKenzie, S. B., Lee, J.-Y., & Podsakoff, N. P.
(2003). Common method biases in behavioral research: A critical review
of the literature and recommended remedies. *Journal of Applied
Psychology, 88*(5), 879–903.
[doi:10.1037/0021-9010.88.5.879](https://doi.org/10.1037/0021-9010.88.5.879)

## See also

[`common_method_marker`](https://yelleknek.github.io/DMAR/reference/common_method_marker.md)
for the marker-variable adjustment.

Other multivariate and latent variable methods:
[`average_variance_extracted()`](https://yelleknek.github.io/DMAR/reference/average_variance_extracted.md),
[`bifactor_indices()`](https://yelleknek.github.io/DMAR/reference/bifactor_indices.md),
[`cfa_1()`](https://yelleknek.github.io/DMAR/reference/cfa_1.md),
[`cfa_2()`](https://yelleknek.github.io/DMAR/reference/cfa_2.md),
[`ci_bifactor_indices()`](https://yelleknek.github.io/DMAR/reference/ci_bifactor_indices.md),
[`ci_eigenvalue()`](https://yelleknek.github.io/DMAR/reference/ci_eigenvalue.md),
[`common_method_adjusted_r()`](https://yelleknek.github.io/DMAR/reference/common_method_adjusted_r.md),
[`common_method_marker()`](https://yelleknek.github.io/DMAR/reference/common_method_marker.md),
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
set.seed(113)
f <- rnorm(200)
d <- data.frame(
  x1 = f + rnorm(200), x2 = f + rnorm(200), x3 = f + rnorm(200),
  x4 = rnorm(200),     x5 = rnorm(200),     x6 = rnorm(200)
)
common_method_single_factor(d)
#>  term               value
#>  variance_explained 0.239
#>  n_items            6    

# The same screen from the summary statistics a paper reports.
common_method_single_factor(S = cov(d))
#>  term               value
#>  variance_explained 0.239
#>  n_items            6    
```
