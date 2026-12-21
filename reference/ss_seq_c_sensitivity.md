# Monte Carlo Sensitivity of the Sequential Fixed-Width Procedure

Simulates the purely sequential fixed-width confidence interval
procedure of
[`ss_seq_c`](https://yelleknek.github.io/DMAR/reference/ss_seq_c.md)
under a known data generating mechanism, reporting the distribution of
the stopping sample size and the empirical coverage of the fixed-width
interval. The two quantities to read are the ratio of the mean stopping
size to the oracle \\n^\*\\ (first-order efficiency: the ratio
approaches 1 as the target half-width shrinks) and the coverage
(asymptotic consistency: coverage approaches 1 - 2\\\alpha\\). The
normal quantile rule stops slightly early at wide targets, the
finite-sample undershoot anticipated by Woodroofe (1977); the *t*
quantile rule corrects it at a small cost in sample size.

## Usage

``` r
ss_seq_c_sensitivity(
  c_weights,
  half_width,
  true_sd,
  true_means = NULL,
  alpha_level = 0.05,
  quantile = c("t", "normal"),
  m0 = 10L,
  G = 1000L,
  seed = NULL
)
```

## Arguments

- c_weights:

  The contrast weights. The weights must sum to zero with the positive
  weights summing to 1 and the negative weights to -1.

- half_width:

  The target half-width \\h\\ of the 100(1 - 2\\\alpha\\)% interval, in
  raw units of the response.

- true_sd:

  The data generating error standard deviation: a single value applied
  to every group.

- true_means:

  Optional vector of data generating group means, aligned with
  `c_weights`. Default all zero, so the true contrast is 0.

- alpha_level:

  One-sided rate per bound; the interval is at confidence level 1 -
  2\\\alpha\\. Default `0.05`.

- quantile:

  `"t"` (default) or `"normal"`; see
  [`ss_seq_c`](https://yelleknek.github.io/DMAR/reference/ss_seq_c.md).

- m0:

  Pilot sample size per group. Default `10`.

- G:

  The number of data sets generated for the run. The default is 1000.

- seed:

  Optional integer seed. Default `NULL` (the current RNG state is used).
  When supplied, the caller's RNG state is restored on exit.

## Value

A `data.frame` with rows `n_star` (the oracle total sample size an
investigator with known \\\sigma\\ would use), `mean_N`, `median_N`,
`sd_N` (the stopping total across replications), `ratio_mean_N_n_star`,
`coverage` (the proportion of replications whose \\\hat\psi_N \pm h\\
interval covered the true contrast), `se_coverage` (its simulation
standard error), and the input echoes `half_width`, `true_contrast` (the
population contrast implied by `c_weights` and `true_means`), `true_sd`,
`alpha_level`, and `m0`.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

**Simulation design.** Each replication samples the groups with nonzero
weights in balanced fashion (one observation per group per step) from
normal populations with common `true_sd`, starting at `m0` per group,
and stops at the first step satisfying the
[`ss_seq_c`](https://yelleknek.github.io/DMAR/reference/ss_seq_c.md)
criterion with the pooled variance estimate. Equal growth is the
cost-optimal allocation of Chattopadhyay, Bandyopadhyay, Kelley, and
Padalunkal (2025, Theorem 1) when the costs, the standard deviations,
and the sizes of the weights are equal; unequal costs change the optimal
allocation but not the logic.

**The oracle.** With known \\\sigma\\ and balanced allocation over the
\\J_0\\ groups with nonzero weights, the fixed-width requirement is
\\n^\* = z\_{1-\alpha}^2\\ \sigma^2 J_0 \sum_j c_j^2 / h^2\\ in total.
The sequential procedure spends about \\n^\*\\ without knowing
\\\sigma\\, which is its point.

## The record of the simulation

Every sensitivity function of the package summarizes its replications
over one denominator: the replications that produced a confidence
interval (for a power sensitivity function, a test). The proportion of
intervals that met the width target (`pct_ci_less_width`), the
proportions of intervals that missed the true value, and the summaries
of the widths are all taken over those replications. A replication
without an interval is in none of these rows. It is counted, and the
returned table carries the counts in its attribute `simulation`, a list
read with `attr(x, "simulation")`:

- `attempted`:

  the number of replications asked for (`G`).

- `returned`:

  the number that produced an interval (a test).

- `failed`:

  the number that did not (`attempted - returned`).

- `denominator`:

  the number of replications the rows named above are taken over, which
  is `returned`.

- `width_target_probability`:

  the proportion of the replications with an interval whose interval met
  the width target, the value of the `pct_ci_less_width` row; `NA` for a
  function or a call without a width target, and when no replication
  produced an interval.

- `width_target_mc_ci`:

  the exact binomial (Clopper–Pearson) limits for that proportion, at
  the confidence level of the table. They describe the error of the
  simulation, which shrinks as `G` grows, and nothing else.

A function that records more about its run adds elements to the list,
and its help page names them. The line "Replications" beneath the
printed table gives `G`, and the three counts when a replication was
without an interval. With many replications without an interval the rows
describe only the studies in which the interval could be formed, so
`failed` is to be reported beside them.

## References

Chattopadhyay, B., Bandyopadhyay, T., Kelley, K., & Padalunkal, J. J.
(2025). A sequential approach for noninferiority or equivalence of a
linear contrast under cost constraints. *Psychological Methods, 30*(2),
425–439. [doi:10.1037/met0000570](https://doi.org/10.1037/met0000570)

Chow, Y. S., & Robbins, H. (1965). On the asymptotic theory of
fixed-width sequential confidence intervals for the mean. *The Annals of
Mathematical Statistics, 36*(2), 457–462.

Ghosh, M., Mukhopadhyay, N., & Sen, P. K. (1997). *Sequential
estimation*. Wiley.

Woodroofe, M. (1977). Second order approximations for sequential point
and interval estimation. *The Annals of Statistics, 5*(5), 984–995.

## See also

[`ss_seq_c`](https://yelleknek.github.io/DMAR/reference/ss_seq_c.md),
[`ss_aipe_c`](https://yelleknek.github.io/DMAR/reference/ss_aipe_c.md),
[`ss_power_equivalence_c`](https://yelleknek.github.io/DMAR/reference/ss_power_equivalence_c.md)

Other sequential estimation:
[`ss_seq_c()`](https://yelleknek.github.io/DMAR/reference/ss_seq_c.md),
[`ss_seq_two_phase()`](https://yelleknek.github.io/DMAR/reference/ss_seq_two_phase.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# A two-group contrast, target half-width 2.5, error SD 15.67:
# the t-quantile rule stops near the oracle with near-nominal
# coverage. (G kept small here for speed; use G = 2000 or more in
# earnest.)
ss_seq_c_sensitivity(
  c_weights = c(1, -1), half_width = 2.5,
  true_sd = 15.67, G = 200, seed = 113
)
#>  term                value  
#>  n_star              425.180
#>  mean_N              428.160
#>  median_N            430    
#>  sd_N                30.954 
#>  ratio_mean_N_n_star 1.007  
#>  coverage            0.885  
#>  se_coverage         0.023  
#>  half_width          2.500  
#>  true_contrast       0      
#>  true_sd             15.670 
#>  alpha_level         0.050  
#>  m0                  10     
#> 
#> Replications: 200
#> 
#> Confidence level: 90%
```
