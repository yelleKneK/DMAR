# Reassess an SRMR Interval-Width Target in Another Population

Generate fresh studies at the sample size selected by
[`ss_aipe_srmr`](https://yelleknek.github.io/DMAR/reference/ss_aipe_srmr.md)
under an alternative covariance matrix or distribution. The measurement
model, interval level, width target and assurance criterion come from
the original plan. The example requires the suggested package lavaan.

## Usage

``` r
ss_aipe_srmr_sensitivity(
  plan,
  true_cov_matrix = NULL,
  specified_N = NULL,
  distribution = NULL,
  df_t = NULL,
  G = NULL,
  seed = NULL,
  progress = NULL,
  estimator = NULL
)
```

## Arguments

- plan:

  A result of
  [`ss_aipe_srmr`](https://yelleknek.github.io/DMAR/reference/ss_aipe_srmr.md).

- true_cov_matrix:

  Covariance of the sensitivity population. The default reruns the
  original population as a replication.

- specified_N:

  Optional explicit N, including when the candidate grid produced no
  selected N.

- distribution, df_t:

  Sensitivity population family and Student degrees of freedom. Defaults
  inherit the plan.

- G:

  Number of new studies. Defaults to the original number. Use a fresh
  seed for an independent replication of an earlier seeded study.

- seed:

  Optional local random seed. A supplied seed preserves the calling
  session's random-number state.

- progress:

  Optional callback `progress(done, total)` after each attempted study.
  Returning `FALSE` cancels the run.

- estimator:

  Raw-study analysis estimator. `"ML"` uses normal-theory residual
  inference; `"MLR"` uses fourth moments estimated from the raw
  responses. The default selects ML when planning normal responses and
  MLR for Student responses. The sensitivity function inherits the
  plan's estimator unless changed explicitly, so a population change can
  be examined on its own.

## Value

A one-row
[`ss_aipe_srmr`](https://yelleknek.github.io/DMAR/reference/ss_aipe_srmr.md)
result on the new population, with `planned_N` giving the original
selection.

## Examples

``` r
V <- matrix(.4, 4, 4)
diag(V) <- 1
dimnames(V) <- list(letters[1:4], letters[1:4])
plan <- ss_aipe_srmr("f =~ a + b + c + d", V, .1, N = 150L, G = 2)
ss_aipe_srmr_sensitivity(plan, distribution = "t", specified_N = 150L, G = 2)
#>  N   population_srmr attempted usable failed mean_width mean_width_mcse narrow
#>  150 0.000           2         2      0      0.080      0.017           2     
#>  width_assurance assurance_mc_lower assurance_mc_upper covered coverage
#>  1.000           0.342              1.000              1       0.500   
#>  coverage_mc_lower coverage_mc_upper unconditional_coverage
#>  0.095             0.905             0.500                 
```
