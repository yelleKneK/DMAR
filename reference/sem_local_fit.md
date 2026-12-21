# Inspect Local SEM Residuals and Prespecified Omitted Paths

Reports pairwise residuals with uncertainty. Supply candidate loadings,
regressions or residual covariances to request a modification index and
expected parameter change for each proposed path.

## Usage

``` r
sem_local_fit(fit, candidates = NULL, conf_level = 0.95)
```

## Arguments

- fit:

  Admissible, single-group, single-level continuous lavaan ML fit of
  complete independent cases or a covariance matrix. The residuals use
  the same domain as
  [`sem_residual_fit`](https://yelleknek.github.io/DMAR/reference/sem_residual_fit.md).

- candidates:

  Optional data frame with `lhs`, `op` and `rhs`, identifying distinct
  paths fixed at zero for scientific reasons. Operators are `"=~"`,
  `"~"` and `"~~"`. Candidate score tests require ordinary normal-theory
  ML and an unconstrained interior solution. Omit this argument for
  residuals alone.

- conf_level:

  Confidence level of each two-sided residual interval.

## Value

A named list with `residuals`, `candidates`, and the nominal
`conf_level`. Residuals are given in the observed variable order.
Candidates retain the supplied order.

## Details

The residual is observed minus implied covariance divided by the product
of the observed standard deviations (Bentler scaling). Its standard
error uses lavaan's unstructured H1 covariance. Limits are pointwise
normal intervals. Cells with zero or unavailable standard errors retain
their estimated residual and have no interval or test. Residual p-values
receive a Holm adjustment across all off-diagonal pairs. The candidate
score tests receive a separate Holm adjustment across the prespecified
candidates.

A one-degree-of-freedom modification index tests a single path fixed at
zero. The expected parameter change is a one-step prediction of the
change on freeing that path. `sepc_all` expresses it on the fully
standardized scale. The asymptotic tests require regular identification
and an interior null. Variance components on a boundary, equality and
inequality restrictions, and paths chosen after inspecting the output
require different inference. No path is added or refitted.

## References

Maydeu-Olivares, A. (2017). Maximum likelihood estimation of structural
equation models for continuous data: Standard errors and goodness of
fit. *Structural Equation Modeling, 24*, 383–394.
[doi:10.1080/10705511.2016.1269606](https://doi.org/10.1080/10705511.2016.1269606)

## Examples

``` r
fit <- lavaan::cfa("visual =~ x1 + x2 + x3
                    speed =~ x7 + x8 + x9",
                   data = lavaan::HolzingerSwineford1939)
paths <- data.frame(lhs = "visual", op = "=~", rhs = "x9")
out <- sem_local_fit(fit, paths)
out$candidates
#>      lhs op rhs      mi       epc  sepc_all      p_value       p_holm
#> 1 visual =~  x9 35.5213 0.6587512 0.5081278 2.522766e-09 2.522766e-09
```
