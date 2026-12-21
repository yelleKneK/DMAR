# Plan a Two-Sample Rank-Sum Test From Cliff's Delta

Estimate power under an equal-variance normal location shift for two
independent groups. Delta alone does not determine power for arbitrary
distributions. This design assumes continuous scores without ties.

## Usage

``` r
ss_power_cliff_delta(
  true_delta,
  candidate_sizes = NULL,
  specified_N = NULL,
  ratio = 1,
  desired_power = 0.85,
  alpha_level = 0.05,
  alternative = "two.sided",
  G = 1000L,
  seed = NULL
)
```

## Arguments

- true_delta:

  Population dominance probability difference in (-1, 1).

- candidate_sizes:

  Possible group-one sizes, checked in ascending order. Supply these to
  plan a sample size, or give `specified_N` to check one design.

- specified_N:

  Optional vector of two integer group sizes for evaluation.

- ratio:

  Ratio of first- to second-group size for planning. The second group
  size is rounded upward.

- desired_power:

  Target rejection probability in the grid search.

- alpha_level:

  Significance level of the rank-sum test.

- alternative:

  Two-sided, greater or less dominance in group one.

- G:

  Number of simulated studies per design. Default 1000.

- seed:

  Optional simulation seed. A supplied seed preserves the caller's
  random-number state.

## Value

A planning table with group sizes, observed power and Monte Carlo
limits. The search attribute retains all evaluated search candidates.

## Details

Each simulated sample is tested using the large-sample normal rank-sum
test, without continuity correction. In small samples the actual null
rejection probability differs from its nominal level. The search selects
the first candidate meeting the simulated target and independently
evaluates its power on fresh draws. It reports a binomial Monte Carlo
interval for that evaluation.

## Examples

``` r
ss_power_cliff_delta(.4, specified_N = c(30, 40), G = 100, seed = 41)
#>  term         value
#>  N            70   
#>  n_1          30   
#>  n_2          40   
#>  actual_power 0.840
#>  mc_lower     0.753
#>  mc_upper     0.906
#>  G            100  
#>  rejected     84   
#>  true_delta   0.400
#>  alpha_level  0.050
```
