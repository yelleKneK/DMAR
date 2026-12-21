# Complete, Minimal or Proportional Power for All Pairwise Comparisons

Plan a balanced, fixed-effects one-way experiment with independent
normal observations and a common variance. Specify the familywise
success criterion and the single-step analysis procedure.

## Usage

``` r
ss_power_pairwise_family(
  means,
  sd,
  criterion,
  procedure = c("tukey", "bonferroni", "scheffe", "none"),
  method = c("simulation", "quadrature"),
  desired_power = 0.85,
  alpha_level = 0.05,
  specified_n_per_group = NULL,
  G = 10000L,
  seed = NULL,
  max_n_per_group = 100000L
)
```

## Arguments

- means:

  Vector of population group means. Equal values identify true pairwise
  nulls. At least one pair must differ for planning.

- sd:

  Common positive within-group standard deviation.

- criterion:

  Plan for rejection of all false nulls (complete), at least one
  (minimal), or the mean proportion rejected (proportional).

- procedure:

  Tukey's all-pairs test, two-sided Bonferroni, Scheffe's all-contrasts
  critical value, or unadjusted two-sided t tests.

- method:

  Simulation evaluates general designs. Quadrature computes the joint
  probabilities for two groups, or four balanced groups whose means
  comprise two distinct pairs of equal values.

- desired_power:

  Desired statistical power (default 0.85)

- alpha_level:

  Type I error rate (default 0.05)

- specified_n_per_group:

  Optional group size for power evaluation.

- G:

  Number of Monte Carlo replications when simulating.

- seed:

  Optional simulation seed.

- max_n_per_group:

  Maximum group size to search.

## Value

A fitted planning table with sample sizes, attained power for the chosen
criterion, the three powers, true familywise error and, for simulation,
a Monte Carlo standard error for each estimate.

## Details

Each replication draws independent group means and one shared residual
mean square. This preserves dependence among tests. Complete and minimal
power concern only pairs whose population means differ. True familywise
error concerns at least one rejection among the pairs whose means
coincide. Proportional power is also available directly as the mean of
the marginal noncentral t powers. Simulation planning reuses the same
underlying normal and uniform draws at each size and checks ascending
sizes until first attainment. Monte Carlo error is computed from the
replication-level outcome for each measure, including the fraction of
false nulls rejected.

## References

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data* (4th ed.), Chapter 5.

## Examples

``` r
ss_power_pairwise_family(c(54, 54, 46, 46),
  sd = 10, criterion = "complete",
  method = "quadrature", specified_n_per_group = 30
)
#>  term                  value
#>  specified_n_per_group 30   
#>  total_N               120  
#>  actual_power          0.366
#>  complete              0.366
#>  minimal               0.940
#>  proportional          0.688
#>  true_familywise_error 0.021
```
