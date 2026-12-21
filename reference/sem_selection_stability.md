# Bootstrap the Selection Frequency of Competing SEMs

Resamples cases once per draw, fits every candidate to those same cases,
and compares their information criteria. Observed rankings come from
[`compare_sem`](https://yelleknek.github.io/DMAR/reference/compare_sem.md).
Supply jointly comparable, prespecified models. The example requires the
suggested package lavaan.

## Usage

``` r
sem_selection_stability(
  fits,
  criterion = "BIC",
  B = 1000L,
  seed = NULL,
  tie_tolerance = 1e-08
)
```

## Arguments

- fits:

  Named list of two or more admissible lavaan maximum likelihood fits to
  the same raw continuous-variable data. With multiple groups, cases are
  resampled within group and observed group sizes stay fixed.

- criterion:

  One of `"BIC"`, `"AIC"`, `"SABIC"`, or `"HBIC"`. The original and
  bootstrap comparisons use the same criterion and penalty.

- B:

  Number of paired bootstrap attempts, a positive integer.

- seed:

  Optional integer seed. A supplied seed restores the caller's random
  number stream on return.

- tie_tolerance:

  Absolute difference from the minimum criterion at which models are
  considered tied, in criterion units.

## Value

A named list. `observed` is the original comparison. `selection` gives
per-model sole wins, tied-best counts, and the split-tie selection
share. `counts` records attempts, usable and failed comparisons, and
usable ties. `draws` retains the criterion, status and selection credit
for each attempt and model.

## Details

Selection frequencies describe stability under case resampling of the
observed data and the candidate set. They do not estimate a posterior
probability for a model or guarantee replication. The denominator is the
number of draws in which every candidate produced a converged,
admissible fit and a finite criterion. A model in a tie receives equal
credit with the other tied models. Sole wins and ties are also reported
as counts. If every comparison fails, the frequency is undefined. The
per-model status records the first fitting or evaluation error within
each model in each draw.

Cases must be independent within each group. Observed missingness
patterns travel with case draws when the fits used FIML. A covariance
matrix alone, auxiliary-variable fits, two-stage likelihoods, sampling
weights and clustered observations require different resampling designs.

## References

Lubke, G. H., & Campbell, I. (2016). Inference based on the best-fitting
model can contribute to the replication crisis. *Structural Equation
Modeling, 23*, 479–490.
[doi:10.1080/10705511.2016.1141355](https://doi.org/10.1080/10705511.2016.1141355)

Lubke, G. H., Campbell, I., McArtor, D., Miller, P., Luningham, J., &
van den Berg, S. M. (2017). Assessing model selection uncertainty using
a bootstrap approach: An update. *Structural Equation Modeling, 24*,
230–245.
[doi:10.1080/10705511.2016.1252265](https://doi.org/10.1080/10705511.2016.1252265)

## Examples

``` r
a <- lavaan::cfa("v =~ x1 + x2 + x3 + x4",
                 data = lavaan::HolzingerSwineford1939)
b <- update(a, model = "v =~ x1 + x2 + x3 + x4; x2 ~~ x3")
# A small resample count keeps this example brief.
sem_selection_stability(list(a = a, b = b), B = 5, seed = 140)
#> $observed
#>  term value    delta relative_weight log_evidence_best_over_model npar
#>  b    3664.934 0.000 0.936           0.000                        9   
#>  a    3670.286 5.352 0.064           2.676                        8   
#> 
#> Criterion: BIC (smaller is preferred); N = 301; 2 models.
#> Checked: the same cases and data values, observed variables, missing data method (missing = "listwise"), and mean structure (meanstructure = FALSE); no exogenous variables conditioned on.
#> relative_weight: approximate posterior probability of each model within this set under equal prior odds; log_evidence_best_over_model: approximate log Bayes factor of the best model over each.
#> 
#> $selection
#>   model sole_wins tied_best share
#> 1     a         0         0     0
#> 2     b         4         0     1
#> 
#> $counts
#> attempted    usable    failed      tied 
#>         5         4         1         0 
#> 
#> $draws
#>    attempt model    value
#> 1        1     a 3630.919
#> 2        2     a 3642.817
#> 3        3     a 3705.004
#> 4        4     a 3687.296
#> 5        5     a 3707.397
#> 6        1     b 3614.901
#> 7        2     b       NA
#> 8        3     b 3697.309
#> 9        4     b 3684.575
#> 10       5     b 3699.589
#>                                                                                                                                                           status
#> 1                                                                                                                                                             ok
#> 2                                                                                                                                                             ok
#> 3                                                                                                                                                             ok
#> 4                                                                                                                                                             ok
#> 5                                                                                                                                                             ok
#> 6                                                                                                                                                             ok
#> 7  The model in 'fit' has an inadmissible solution (lavaan's post-estimation check finds a negative variance estimate for x1); resolve it before evaluating fit.
#> 8                                                                                                                                                             ok
#> 9                                                                                                                                                             ok
#> 10                                                                                                                                                            ok
#>    credit
#> 1       0
#> 2      NA
#> 3       0
#> 4       0
#> 5       0
#> 6       1
#> 7      NA
#> 8       1
#> 9       1
#> 10      1
#> 
#> $criterion
#> [1] "BIC"
#> 
#> $tie_tolerance
#> [1] 1e-08
#> 
```
