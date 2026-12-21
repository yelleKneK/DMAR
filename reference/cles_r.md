# Common-Language Effect Size for a Correlation

Compute the probability that an outcome passes a specified percentile in
the direction of the association, given that the predictor exceeds its
specified percentile. Liu, Carlson, and Kelley (2019) define this effect
under a bivariate normal model. The default cutoffs are the means.

## Usage

``` r
cles_r(r, x_percentile = 0.5, y_percentile = 0.5)
```

## Arguments

- r:

  Pearson correlation in \[-1, 1\]. A sample correlation gives the
  plug-in estimate. For a jointly normal outcome and its model
  prediction, the multiple correlation can also be supplied.

- x_percentile:

  Marginal percentile of the predictor X, expressed as a proportion from
  0 up to but excluding 1. The conditioning event is X above this
  cutoff. At zero the entire population qualifies.

- y_percentile:

  Marginal percentile of the outcome measured in the direction of
  association, from 0 to 1. For nonnegative r, the event is Y above this
  percentile. For negative r, the event is Y below percentile 1 -
  y_percentile. For example, .8 identifies the upper fifth when r is
  positive and the lower fifth when r is negative.

## Value

A fitted table with one row per input combination. The columns are the
input correlation and percentiles, `y_cutoff_percentile` on the original
Y scale, `y_tail` (above or below), `unconditional_probability` of the
outcome event before selecting on X, and `cles`, its conditional
probability.

## Details

For standardized X and Y, use Y directly when r is nonnegative and
reverse its sign when r is negative. The result is the bivariate normal
probability that X and the oriented Y both exceed their cutoffs, divided
by the probability that X exceeds its cutoff (Equations 7–9). At the
means, this is 0.5 + asin(abs(r))/pi. The conditioning event selects an
interval of X values. A given X exactly equal to the cutoff defines a
different population. A bivariate normal model is required to determine
these probabilities from a correlation alone.

Supply scalars or equal-length vectors. Scalar inputs apply to all rows.
The sign and the returned outcome tail identify the direction even when
opposite correlations yield the same strength of association.

## References

Liu, X. S., Carlson, R., and Kelley, K. (2019). Common language effect
size for correlations. *The Journal of General Psychology, 146*(3),
325–338.
[doi:10.1080/00221309.2019.1585321](https://doi.org/10.1080/00221309.2019.1585321)

## See also

[`cles`](https://yelleknek.github.io/DMAR/reference/cles.md),
[`ci_r`](https://yelleknek.github.io/DMAR/reference/ci_correlation.md)

## Examples

``` r
# Example 1: chances of an above-average son's height given an
# above-average father's height.
cles_r(.40)
#>  r     x_percentile y_percentile y_cutoff_percentile y_tail
#>  0.400 0.500        0.500        0.500               above 
#>  unconditional_probability cles 
#>  0.500                     0.631

# Table 1: ASVAB above the selected percentile given ACT above 22.
cles_r(.767,
  x_percentile = stats::pnorm((22 - 20.9)/4.8),
  y_percentile = seq(.2, .8, by = .1)
)
#>  r     x_percentile y_percentile y_cutoff_percentile y_tail
#>  0.767 0.591        0.200        0.200               above 
#>  0.767 0.591        0.300        0.300               above 
#>  0.767 0.591        0.400        0.400               above 
#>  0.767 0.591        0.500        0.500               above 
#>  0.767 0.591        0.600        0.600               above 
#>  0.767 0.591        0.700        0.700               above 
#>  0.767 0.591        0.800        0.800               above 
#>  unconditional_probability cles 
#>  0.800                     0.983
#>  0.700                     0.953
#>  0.600                     0.903
#>  0.500                     0.828
#>  0.400                     0.726
#>  0.300                     0.593
#>  0.200                     0.429

# X in its upper half, and Y in its lower fifth.
cles_r(-.60, y_percentile = .80)
#>  r      x_percentile y_percentile y_cutoff_percentile y_tail
#>  -0.600 0.500        0.800        0.200               below 
#>  unconditional_probability cles 
#>  0.200                     0.336
```
