# Sample Size or Composite Power for a Factorial ANOVA

Determine the necessary per-cell sample size to achieve a desired level
of composite statistical power in a balanced factorial analysis of
variance, or, given a per-cell sample size, return the realized
composite power. Composite power is the probability that every effect
named in `effects` is statistically significant in the same study, the
quantity a design must be planned against when its conclusion requires
more than one result to hold at once.

## Usage

``` r
ss_power_composite_factorial_anova(
  factor_levels,
  effects,
  true_means = NULL,
  true_sd = NULL,
  desired_power = 0.85,
  alpha_level = 0.05,
  specified_n_per_cell = NULL
)
```

## Arguments

- factor_levels:

  Integer vector of the number of levels of each factor, one entry per
  factor (each at least 2). A `c(2, 3, 2)` argument is a 2 by 3 by 2
  design.

- effects:

  A non-empty list naming the effects in the composite; see
  [`ss_power_composite_factorial_ancova`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova.md)
  for the format. Each element gives the `factors` an effect spans and
  its `true_f` or `true_eta_squared_partial`, unless `true_means` is
  supplied.

- true_means:

  Optional array of population cell means (dimensions `factor_levels`),
  or a numeric vector of length `prod(factor_levels)` in array order,
  from which each effect's Cohen's *f* is read given `true_sd`. When
  supplied, [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
  draws the mean pattern. See
  [`ss_power_composite_factorial_ancova`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova.md).

- true_sd:

  The common within-cell standard deviation of the outcome, required
  with `true_means` and used only there.

- desired_power:

  Desired composite statistical power (default 0.85). Used only when
  `specified_n_per_cell` is `NULL`.

- alpha_level:

  Type I error rate for each individual *F* test (default 0.05), the
  per-test rate rather than a rate for the composite event.

- specified_n_per_cell:

  Per-cell sample size, assumed balanced; if supplied, the realized
  composite power is returned rather than a sample size planned.

## Value

A `data.frame` with `term` and `value` columns, as
[`ss_power_composite_factorial_ancova`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova.md)
returns but with `true_covariate_R2` 0 and `n_covariates` 0. It carries
the `dmar_ss_power` class for
[`tidy`](https://generics.r-lib.org/reference/tidy.html) /
[`glance`](https://generics.r-lib.org/reference/glance.html) and the
`dmar_composite_power_factorial` class for
[`plot()`](https://rdrr.io/r/graphics/plot.default.html).

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

This is the no-covariate case of
[`ss_power_composite_factorial_ancova`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova.md),
named directly. It does not take a covariate; when a covariate belongs
in the model, use
[`ss_power_composite_factorial_ancova`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova.md),
which raises every effect's power for the variance the covariate
explains. With no covariate the composite is exact to quadrature
precision, since the balanced factorial *F* tests are exactly noncentral
*F* and exactly independent given the shared error estimate.

See
[`ss_power_composite_factorial_ancova`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova.md)
for the model, the one-dimensional integral that evaluates the composite
over the shared error estimate, and the figure the
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) method draws.
Naming one effect reproduces
[`ss_power_factorial_anova`](https://yelleknek.github.io/DMAR/reference/ss_power_factorial_anova.md)
exactly.

## References

Maxwell, S. E. (2004). The persistence of underpowered studies in
psychological research: Causes, consequences, and remedies.
*Psychological Methods, 9*, 147–163.

Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). *Designing
experiments and analyzing data: A model comparison perspective* (4th
ed.). Routledge. (See Chapter 7 on factorial designs and Chapter 3 on
statistical power.)

## See also

[`ss_power_composite_factorial_ancova`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova.md)
for the version that admits a covariate;
[`ss_power_factorial_anova`](https://yelleknek.github.io/DMAR/reference/ss_power_factorial_anova.md)
for a single effect

Other sample size for power:
[`power_fisher_exact()`](https://yelleknek.github.io/DMAR/reference/power_fisher_exact.md),
[`ss_aipe_mixed_effects()`](https://yelleknek.github.io/DMAR/reference/ss_aipe_mixed_effects.md),
[`ss_power_R2()`](https://yelleknek.github.io/DMAR/reference/ss_power_R2.md),
[`ss_power_R2_change()`](https://yelleknek.github.io/DMAR/reference/ss_power_R2_change.md),
[`ss_power_R2_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_power_R2_sensitivity.md),
[`ss_power_c()`](https://yelleknek.github.io/DMAR/reference/ss_power_c.md),
[`ss_power_c_ancova()`](https://yelleknek.github.io/DMAR/reference/ss_power_c_ancova.md),
[`ss_power_composite_ancova()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_ancova.md),
[`ss_power_composite_ancova_2group()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_ancova_2group.md),
[`ss_power_composite_anova()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_anova.md),
[`ss_power_composite_factorial_ancova()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova.md),
[`ss_power_composite_factorial_ancova_het()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova_het.md),
[`ss_power_composite_sem()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_sem.md),
[`ss_power_contrast()`](https://yelleknek.github.io/DMAR/reference/ss_power_contrast.md),
[`ss_power_equivalence_c()`](https://yelleknek.github.io/DMAR/reference/ss_power_equivalence_c.md),
[`ss_power_factorial_ancova()`](https://yelleknek.github.io/DMAR/reference/ss_power_factorial_ancova.md),
[`ss_power_factorial_anova()`](https://yelleknek.github.io/DMAR/reference/ss_power_factorial_anova.md),
[`ss_power_indirect_effect()`](https://yelleknek.github.io/DMAR/reference/ss_power_indirect_effect.md),
[`ss_power_mixed_effects()`](https://yelleknek.github.io/DMAR/reference/ss_power_mixed_effects.md),
[`ss_power_one_way_anova()`](https://yelleknek.github.io/DMAR/reference/ss_power_one_way_anova.md),
[`ss_power_pcm()`](https://yelleknek.github.io/DMAR/reference/ss_power_pcm.md),
[`ss_power_r()`](https://yelleknek.github.io/DMAR/reference/ss_power_r.md),
[`ss_power_rc()`](https://yelleknek.github.io/DMAR/reference/ss_power_rc.md),
[`ss_power_reg_coef()`](https://yelleknek.github.io/DMAR/reference/ss_power_reg_coef.md),
[`ss_power_reg_coef_sensitivity()`](https://yelleknek.github.io/DMAR/reference/ss_power_reg_coef_sensitivity.md),
[`ss_power_rm_anova()`](https://yelleknek.github.io/DMAR/reference/ss_power_rm_anova.md),
[`ss_power_sc()`](https://yelleknek.github.io/DMAR/reference/ss_power_sc.md),
[`ss_power_sem()`](https://yelleknek.github.io/DMAR/reference/ss_power_sem.md),
[`ss_power_smd()`](https://yelleknek.github.io/DMAR/reference/ss_power_smd.md),
[`ss_power_split_plot_anova()`](https://yelleknek.github.io/DMAR/reference/ss_power_split_plot_anova.md)

Other composite power:
[`ss_power_composite_ancova()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_ancova.md),
[`ss_power_composite_ancova_2group()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_ancova_2group.md),
[`ss_power_composite_anova()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_anova.md),
[`ss_power_composite_factorial_ancova()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova.md),
[`ss_power_composite_factorial_ancova_het()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_factorial_ancova_het.md),
[`ss_power_composite_sem()`](https://yelleknek.github.io/DMAR/reference/ss_power_composite_sem.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# A 2 by 3 factorial ANOVA whose conclusion needs both main effects. Plan
# against their composite, not against either one alone.
ss_power_composite_factorial_anova(
  factor_levels = c(2, 3),
  effects = list(
    list(factors = 1, true_f = 0.25),
    list(factors = 2, true_f = 0.20)
  ),
  desired_power = 0.80
)
#>  term                 value 
#>  necessary_n_per_cell 43    
#>  total_N              258   
#>  composite_power      0.806 
#>  df_error             252   
#>  power_1              0.979 
#>  power_2              0.823 
#>  true_f_1             0.250 
#>  true_f_2             0.200 
#>  df_1                 1     
#>  df_2                 2     
#>  noncentral_f_parm_1  16.125
#>  noncentral_f_parm_2  10.320
#>  true_covariate_R2    0     
#>  n_covariates         0     
#>  cells                6     
#>  alpha_level          0.050 
#>  desired_power        0.800 

# Realized composite power at 25 per cell for a main effect and the
# three-way interaction of a 2 by 2 by 2 design.
ss_power_composite_factorial_anova(
  factor_levels = c(2, 2, 2),
  effects = list(
    list(factors = 1, true_f = 0.30, label = "A"),
    list(factors = c(1, 2, 3), true_f = 0.25, label = "AxBxC")
  ),
  specified_n_per_cell = 25
)
#>  term                    value 
#>  specified_n_per_cell    25    
#>  total_N                 200   
#>  composite_power         0.929 
#>  df_error                192   
#>  power_A                 0.988 
#>  power_AxBxC             0.940 
#>  true_f_A                0.300 
#>  true_f_AxBxC            0.250 
#>  df_A                    1     
#>  df_AxBxC                1     
#>  noncentral_f_parm_A     18.000
#>  noncentral_f_parm_AxBxC 12.500
#>  true_covariate_R2       0     
#>  n_covariates            0     
#>  cells                   8     
#>  alpha_level             0.050 

# Naming one effect reproduces the single-effect planner exactly.
ss_power_composite_factorial_anova(
  factor_levels = c(2, 3), effects = list(list(factors = 2, true_f = 0.25)),
  specified_n_per_cell = 20
)
#>  term                 value
#>  specified_n_per_cell 20   
#>  total_N              120  
#>  composite_power      0.675
#>  df_error             114  
#>  power_2              0.675
#>  true_f_2             0.250
#>  df_2                 2    
#>  noncentral_f_parm_2  7.500
#>  true_covariate_R2    0    
#>  n_covariates         0    
#>  cells                6    
#>  alpha_level          0.050
ss_power_factorial_anova(
  factor_levels = c(2, 3), effect_indices = 2,
  true_f = 0.25, specified_n_per_cell = 20
)
#>  term                 value
#>  specified_n_per_cell 20   
#>  total_N              120  
#>  df_effect            2    
#>  df_error             114  
#>  noncentral_f_parm    7.500
#>  actual_power         0.675

# The figure of the purported population effect sizes.
plot(ss_power_composite_factorial_anova(
  factor_levels = c(2, 3),
  effects = list(
    list(factors = 1, true_f = 0.25),
    list(factors = 2, true_f = 0.20)
  ),
  specified_n_per_cell = 30
))


# Stating the effects as population cell means with a common within-cell SD.
# plot() then draws the mean pattern, with error bars of one SD.
cell_means <- matrix(c(
  10, 12, 11,
  13, 12, 16
), nrow = 2, byrow = TRUE)
plot(ss_power_composite_factorial_anova(
  factor_levels = c(2, 3), true_means = cell_means, true_sd = 4,
  effects = list(
    list(factors = 1, label = "A"),
    list(factors = 2, label = "B")
  ),
  specified_n_per_cell = 30
))

```
