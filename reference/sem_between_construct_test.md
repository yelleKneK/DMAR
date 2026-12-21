# Test Between-Construct Restrictions in a Correlated Factor Model

Compares a correlated simple-structure CFA with a reference covariance
model that retains the one-factor structure inside every block and frees
every cross-block observed covariance. The likelihood ratio tests the
additional restrictions on associations between blocks.

## Usage

``` r
sem_between_construct_test(data, factors)
```

## Arguments

- data:

  Data frame of independent cases with continuous numeric items. Other
  columns have no bearing on the sample.

- factors:

  Named list of at least two disjoint sets of at least three item names.
  Factor and item names must be distinct, syntactic R names. The first
  item in each set fixes its factor's positive orientation.

## Value

A table with the likelihood-ratio `statistic`, `df`, `p_value` and `N`.
Attributes retain both fitted models, original complete-case indices,
fit statistics and reference diagnostics.

## Details

Uses ordinary normal-theory ML and independent cases complete on all
selected continuous indicators. The reference uses orthogonal latent
blocks and one unrestricted nuisance coefficient per cross-block item
pair. These coefficients parameterize the observed cross-block
covariances. They have no interpretation as a covariance matrix of
measurement errors. That nuisance matrix can consequently be indefinite.
The implied observed covariance must remain positive definite, and the
within-block residual variances and latent variances must be positive.
Both fits must converge and have full-rank local Jacobians.

For \\k\\ factors with \\p_i\\ indicators each, the df contrast is
\\\sum\_{i\<j}p_i p_j-k(k-1)/2\\. It is distinct from the sum of the
separate one-factor chi-squares. The test is asymptotic and presumes
regular identification, normally distributed observations and a
correctly specified joint model under the null. A small p-value cannot
identify a particular item or cross-loading.

## Examples

``` r
blocks <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6),
               speed = paste0("x", 7:9))
sem_between_construct_test(lavaan::HolzingerSwineford1939, blocks)
#>  term                           statistic df p_value  N  
#>  between_construct_restrictions 85.306    24 < 0.0001 301
```
