# Signed Phi and Cramer's V for Contingency Tables

Estimate the signed association between two binary variables, or the
strength of nominal association in a rectangular table. Both variables
have random margins under multinomial sampling.

## Usage

``` r
phi(counts, conf_level = 0.95)

cramers_V(
  counts = NULL,
  conf_level = 0.95,
  ci_method = "noncentral_chisq",
  data = NULL,
  alpha_lower = NULL,
  alpha_upper = NULL,
  B = 2000L,
  seed = NULL
)
```

## Arguments

- counts:

  A two-by-two count table for phi, or any count table with at least two
  rows and columns for Cramer's V. Margins must be positive. For phi the
  positive diagonal joins the first row to the first column and the
  second row to the second column. For Cramer's V, a Pearson
  independence test from
  [`stats::chisq.test()`](https://rdrr.io/r/stats/chisq.test.html) is
  also accepted. The statistic is recomputed from its observed counts
  without continuity correction. Numeric data frames supplied as
  `counts` are count tables.

- conf_level:

  Nominal confidence level.

- ci_method:

  Interval for Cramer's V. The default `"noncentral_chisq"` transforms
  each noncentrality limit directly. `"smithson"` adds the degrees of
  freedom before the transformation, following Smithson (2003) and
  `confintr::ci_cramersv()`. `"percentile"` requests a paired bootstrap
  interval. See Details for their coverage.

- data:

  A two-column data frame of paired categorical observations for
  Cramer's V. Supply either `counts` or `data`. Rows missing either
  variable and unobserved categories are omitted.

- alpha_lower, alpha_upper:

  Error probabilities for the lower and upper limits of V. Supply both
  for unequal tails. A zero lower allocation fixes the lower bound at
  zero; a zero upper allocation fixes the upper at one. Without these
  arguments the total error is split equally.

- B:

  Number of attempted bootstrap samples for a bootstrap interval.

- seed:

  Optional integer seed. A supplied seed preserves the caller's
  random-number state.

## Value

A fitted table with the interval, coefficient, sample size, and
uncorrected Pearson statistic and degrees of freedom. Its `ci_method`
attribute identifies the interval construction.

## Details

Phi is the Pearson correlation of the two binary indicators. Its
interval is the smallest interval containing two others. The first uses
the multinomial delta-method variance of the correlation at the
estimate, transformed by Fisher's hyperbolic arctangent. At a perfect
sample correlation, the delta standard error is zero, and a conservative
interval is obtained instead by simultaneously bounding the two marginal
probabilities and their intersection using three Bonferroni-adjusted
exact binomial intervals. The second contains each value \\\phi_0\\ for
which the squared difference between the estimate and \\\phi_0\\ is at
most the one-degree-of-freedom chi-square critical value times the
delta-method variance evaluated at the cell probabilities with the
observed margins and correlation \\\phi_0\\. At \\\phi_0 = 0\\ that
statistic is Pearson's chi-square, so the interval contains zero
whenever Pearson's test retains independence at the interval's level.
The observed margins limit the correlations they allow, and a limit of
the second interval can stop at that edge.

The first interval alone is too short when one category of each variable
is rare, so that the smallest expected count (N times the product of a
row and a column proportion) is small: its variance, estimated at the
observed proportions, is then often too small near zero. With row
proportions .9 and .1 and column proportions .8 and .2 at N = 60, where
the smallest expected count is 1.2, nominal 95% delta-method intervals
contained phi in .698 of samples at independence and .831 at phi = .1.
The second interval alone can stop short at the margin edge away from
zero. Over every possible table in 34 designs (balanced margins, .7 and
.3 by .6 and .4, and .9 and .1 by .8 and .2; N = 60 and 300; phi from
-.3 to .9), the nominal 95% interval reported here contained phi in .945
to .992 of samples. Its expected width was within 6% of the delta-method
width except with the most unequal margins, where it was up to 59%
wider. The `chisq` and `df` rows give Pearson's test of independence.

Cramer's V is the square root of the uncorrected Pearson chi-square
statistic divided by \\N m\\, where \\m=\min(r-1,c-1)\\. The two
analytical methods invert the requested tails of the noncentral
chi-square distribution using
[`ci_nc_chisq`](https://yelleknek.github.io/DMAR/reference/ci_nc_chisq.md).
The default direct method maps each noncentrality limit \\\lambda\\ to
\\\sqrt{\lambda/(N m)}\\, bounded by one. Its lower limit is zero
exactly when Pearson's test retains independence at `alpha_lower`. When
the statistic is at or below the central chi-square quantile for
`alpha_upper`, no nonnegative noncentrality reaches the upper tail, and
simultaneous exact binomial bounds on cell and marginal probabilities
give a conservative upper V limit. The `"smithson"` method maps each
limit to \\\sqrt{(\lambda+df)/(N m)}\\, as in Smithson (2003) and
`confintr::ci_cramersv()`. A zero lower noncentrality gives a lower V
limit of zero, limits are bounded by one, and if no upper noncentrality
exists, the upper V limit is one. DMAR searches the full nonnegative
range for each root. At low confidence levels this can give a positive
lower limit when the narrower numerical search in
`confintr::ci_cramersv()` returns zero. For large noncentralities the
tails are evaluated as Poisson mixtures of central chi-square
distributions. Small expected counts can impair the chi-square
approximation.

The direct method is the default because Smithson's mapping cannot give
a lower limit strictly between zero and \\\sqrt{df/(N m)}\\: a zero
lower noncentrality gives zero, and any positive one gives at least that
value. For a two-by-three table this gap is .183 at N = 60 and .045 at N
= 1,000, so at any sample size the Smithson interval contains a V near
the gap less often than nominal. Thirteen two-by-three designs were
evaluated, with balanced margins or with row proportions .8 and .2 and
column proportions .6, .3 and .1, and V from 0 to .5. Over every
possible table at N = 60, nominal 95% Smithson intervals contained V in
.849 to .983 of samples and direct intervals in .949 to .991. In 20,000
simulated samples per design at N = 150, 300 and 1,000, the rates were
.869 to .992 for Smithson intervals and .944 to .993 for direct
intervals. Mean direct widths ranged from 19% narrower to 10% wider than
Smithson widths. Over every possible two-by-two table with balanced
margins, V from 0 to .7, and N = 60 or 300, direct intervals contained V
in .954 to .994 of samples and Smithson intervals in .915 to .995. Use
`"smithson"` to reproduce Smithson (2003) or `confintr::ci_cramersv()`.

Both analytical intervals rely on the noncentral chi-square distribution
of the Pearson statistic, an approximation for associations near
independence. Away from independence with unequal margins the statistic
varies more than that distribution allows. For a two-by-two table with
row proportions .9 and .1 and column proportions .8 and .2, both
intervals contained V in .884 to .903 of samples at V = .3 and N = 60
and 300, and the direct interval in .927 at V = .1 and N = 300. For a
two-by-two table, `phi()` estimates the same strength with its sign and
contained phi in .945 to .974 of samples in those designs.

The bootstrap resamples whole categorical pairs from the empirical
multinomial distribution, recomputing both margins and the Pearson
statistic. Each percentile limit is mapped to noncentrality by
subtracting its degrees of freedom and truncating at zero, then
transformed as for Smithson's interval. A positive lower V limit also
requires rejection of independence by the Pearson test at `alpha_lower`.
This guards the lower limit at independence, where an ordinary
percentile of the nonnegative V estimates can exclude zero. These are
approximate intervals for fixed table dimensions. Sparse tables and
associations close to a boundary can give poor coverage. A resample with
any empty margin is unavailable. Remaining quantiles are conditional on
positive margins; the returned counts record all attempts. Constant
resampled statistics cannot establish an informative bootstrap limit. In
balanced binary tables with population V = 0.5, nominal 95% percentile
intervals covered in 920 of 1,000 samples of size 60 and 950 of 1,000
samples of size 300. At independence, the corresponding rates were .998
and .993. See
[`dmar_bootstrap`](https://yelleknek.github.io/DMAR/reference/dmar_bootstrap.md).

## References

Agresti, A. (2013). *Categorical data analysis* (3rd ed.), Section
16.1.5. Wiley.

Smithson, M. (2003). *Confidence intervals*, pp. 40–41. Sage.

## Examples

``` r
groups <- rbind(c(10, 14), c(18, 8))
phi(groups)
#>  term     value  ci_method                      
#>  ci_lower -0.518 multinomial_delta_null_variance
#>  phi      -0.277 multinomial_delta_null_variance
#>  ci_upper 0.004  multinomial_delta_null_variance
#>  N        50     multinomial_delta_null_variance
#>  chisq    3.848  multinomial_delta_null_variance
#>  df       1      multinomial_delta_null_variance
#> 
#> Confidence level: 95%
cramers_V(groups)
#>  term      value ci_method       
#>  ci_lower  0.000 noncentral_chisq
#>  cramers_V 0.277 noncentral_chisq
#>  ci_upper  0.555 noncentral_chisq
#>  N         50    noncentral_chisq
#>  chisq     3.848 noncentral_chisq
#>  df        1     noncentral_chisq
#> 
#> Confidence level: 95%
cramers_V(groups, ci_method = "smithson")
#>  term      value ci_method
#>  ci_lower  0.000 smithson 
#>  cramers_V 0.277 smithson 
#>  ci_upper  0.572 smithson 
#>  N         50    smithson 
#>  chisq     3.848 smithson 
#>  df        1     smithson 
#> 
#> Confidence level: 95%
cramers_V(data = mtcars[c("am", "vs")])
#>  term      value ci_method       
#>  ci_lower  0.000 noncentral_chisq
#>  cramers_V 0.168 noncentral_chisq
#>  ci_upper  0.515 noncentral_chisq
#>  N         32    noncentral_chisq
#>  chisq     0.907 noncentral_chisq
#>  df        1     noncentral_chisq
#> 
#> Confidence level: 95%
cramers_V(groups, alpha_lower = 0, alpha_upper = 0.05)
#>  term      value ci_method       
#>  ci_lower  0.000 noncentral_chisq
#>  cramers_V 0.277 noncentral_chisq
#>  ci_upper  0.510 noncentral_chisq
#>  N         50    noncentral_chisq
#>  chisq     3.848 noncentral_chisq
#>  df        1     noncentral_chisq
#> 
#> Confidence level: 95% (one-sided: the upper limit is the 95% upper confidence bound, with tail area 0.05 above it and none below the lower limit)
cramers_V(groups, ci_method = "percentile", B = 500, seed = 1989)
#>  term      value ci_method 
#>  ci_lower  0.000 percentile
#>  cramers_V 0.277 percentile
#>  ci_upper  0.520 percentile
#>  N         50    percentile
#>  chisq     3.848 percentile
#>  df        1     percentile
#> 
#> Confidence level: 95%
#> 
#> Bootstrap: 500 replications, 500 used (0 dropped; at least 400 must be requested)
```
