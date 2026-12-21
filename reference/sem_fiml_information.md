# Expected Information for a Gaussian Model With an Observed Anchor

Compute the per-person Fisher information when one variable is always
observed and the other continuous variables are observed together. Their
observation probability can depend on the anchor. Supply independent
model coordinates and the implied joint mean vector and covariance
matrix.

## Usage

``` r
sem_fiml_information(parameter_estimate, moments, response = 1, data = NULL)
```

## Arguments

- parameter_estimate:

  Named numeric vector of independent coordinates at a regular interior
  point. A smooth equality constraint can be built into the moment
  function. A parameter on an inequality boundary does not have the
  regular likelihood expansion used here.

- moments:

  Function taking the named coordinates and returning a list with a
  named numeric vector `mean` and a symmetric positive definite matrix
  `covariance` with matching row and column names. Put the
  always-observed anchor first. The moments must be smooth in an open
  neighborhood of the supplied coordinates.

- response:

  A single MCAR observation probability in (0, 1\], or a numeric vector
  of length two giving the intercept and slope in a logistic model for
  observing the other variables given the anchor in its original units.
  These mechanism parameters are treated as known and distinct from the
  model parameters.

- data:

  Optional numeric matrix or data frame in the same column order. Each
  independent case must contain the anchor, followed by either all the
  remaining variables or none of them.

## Value

A list with `information_expected` per observation and the average
probability of observing the response block. When data are supplied it
also includes `N`, `log_likelihood`, and the whole-sample
`information_observed`.

## Details

Conditional on the anchor, the Gaussian regression has an affine mean
and a constant covariance. The expected information is the anchor's
information plus the conditional information weighted by the probability
of observing the response block. The first three weighted moments of the
anchor are integrated against its fitted marginal distribution. Smooth
first derivatives of the model moments use central numerical
differences. The optional observed information uses the negative
numerical Hessian of the observed-data log likelihood in the supplied
coordinates. This differentiates through a nonlinear constraint,
including its curvature.

For
[`sem_information_criteria`](https://yelleknek.github.io/DMAR/reference/sem_information_criteria.md),
evaluate at the constrained ML solution. Supply the whole-sample log
likelihood, `N`, the number of independent coordinates, and expected
information per observation. IBIC omits the prior density and depends on
the parameterization. A Laplace approximation to a marginal likelihood
also needs a prior density in those coordinates, with its Jacobian after
reparameterization. Under a fixed distinct response process its
likelihood factor cancels in comparisons on identical records. Changing
the selection process changes the expectation even if the same fraction
of records is complete.

## References

Bollen, K. A., Harden, J. J., Ray, S., & Zavisca, J. (2014). BIC and
alternative Bayesian information criteria in the selection of structural
equation models. *Structural Equation Modeling, 21*, 1–19.
[doi:10.1080/10705511.2014.856691](https://doi.org/10.1080/10705511.2014.856691)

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
[`sem_fit_measures()`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md),
[`sem_information_criteria()`](https://yelleknek.github.io/DMAR/reference/sem_information_criteria.md),
[`sem_residual_fit()`](https://yelleknek.github.io/DMAR/reference/sem_residual_fit.md),
[`sem_sam()`](https://yelleknek.github.io/DMAR/reference/sem_sam.md),
[`simple_structure()`](https://yelleknek.github.io/DMAR/reference/simple_structure.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
distribution <- function(theta) {
  S <- matrix(c(1, theta[1L], theta[1L], 1 + theta[1L]^2), 2, 2)
  dimnames(S) <- list(c("x", "y"), c("x", "y"))
  list(mean = c(x = 0, y = 0), covariance = S)
}
sem_fiml_information(c(slope = 0.4), distribution, response = 0.7)
#> $information_expected
#>       slope
#> slope   0.7
#> 
#> $mean_response
#> [1] 0.7
#> 
```
