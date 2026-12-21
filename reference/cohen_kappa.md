# Cohen's Kappa Coefficient of Inter-Rater Agreement

Computes Cohen's (1960) kappa coefficient of agreement between two
raters on a categorical variable, with optional weighting (linear,
quadratic, or custom) for ordinal categories, following Cohen's (1968)
weighted kappa. Input can be the two raters' classification vectors or a
published \\k \times k\\ frequency table. A confidence interval and a
Wald test of \\H_0\\: \kappa = 0\\ are returned, using the asymptotic
standard error of Fleiss, Cohen, and Everitt (1969).

## Usage

``` r
cohen_kappa(
  rater_1 = NULL,
  rater_2 = NULL,
  table = NULL,
  weights = "unweighted",
  weight_scaling = c("agreement", "disagreement"),
  categories = NULL,
  conf_level = 0.95,
  ci_method = c("wald", "percentile", "bca"),
  B = 10000L,
  seed = NULL
)
```

## Arguments

- rater_1:

  First rater's classification vector (categorical, factor or coercible
  to factor).

- rater_2:

  Second rater's classification vector (same length as `rater_1`;
  categorical, factor or coercible to factor). Together `rater_1` and
  `rater_2` give the two raters' classifications on the same set of
  subjects; pairs in which either is `NA` are dropped before
  computation. SPSS user-defined missing values, which
  `haven::read_sav(user_na = TRUE)` keeps as values of a
  `haven_labelled_spss` vector, are `NA` here (as SPSS and haven's
  [`is.na()`](https://rdrr.io/r/base/NA.html) treat them), whether or
  not haven is loaded, so a code declared missing is never counted as a
  category.

- table:

  A \\k \times k\\ frequency table of joint assignments (rows are rater
  1's categories, columns rater 2's, in the same order), supplied
  instead of `rater_1` and `rater_2`. This is the form in which
  published agreement studies usually report their data. Row and column
  `dimnames`, when present, must match and are used as the category
  labels.

- weights:

  Either the string `"unweighted"` (the default; appropriate for nominal
  categories), `"linear"`, or `"quadratic"`, or a user-supplied square
  numeric weight matrix. A custom matrix is interpreted on the scale
  named by `weight_scaling`. Asymmetric matrices are allowed; see
  *Details*.

- weight_scaling:

  How a custom `weights` matrix is scaled: `"agreement"` (the default;
  diagonal 1, decreasing off-diagonal entries, typically in \\\[0,
  1\]\\) or `"disagreement"` (Cohen's 1968 ratio-scaled disagreement
  weights: zero diagonal, larger entries for graver disagreements). The
  two scalings give identical \\\kappa_W\\; see *Details*.

- categories:

  Optional character vector listing the full category set in display
  order (used both to set the order of the confusion matrix's
  rows/columns and to map ordinal categories to integers \\1, \ldots,
  k\\ for linear and quadratic weighting). When `NULL` (the default) and
  both raters are factors with the same level set, the factor levels are
  used in their own order; otherwise the sorted union of values observed
  in `rater_1` and `rater_2` is used. When supplied, the set must be
  unique, non-missing, and contain every observed rating; an omitted
  category raises an error, because silently dropping the corresponding
  ratings while still dividing by the original sample size would corrupt
  kappa. With `table` input, supply `categories` only when the table has
  no `dimnames`.

- conf_level:

  Nominal confidence level for the interval (default `0.95`). A numeric
  level must be greater than 0 and less than 1.

- ci_method:

  Interval method: `"wald"` (the default, the asymptotic interval from
  the Fleiss, Cohen, and Everitt standard error), `"percentile"`
  (bootstrap percentile), or `"bca"` (bootstrap bias-corrected and
  accelerated).

- B:

  Number of bootstrap replications when `ci_method` is `"percentile"` or
  `"bca"`, a single whole number. Default `10000`, because kappa is
  cheap to recompute on a resample. The fewest accepted at the default
  `conf_level` is 400 for the percentile interval (200 at 0.90, 2000 at
  0.99) and 2000 for the BCa interval (1000 at 0.90, 10000 at 0.99),
  whose adjustment moves the working quantiles into the tails; a smaller
  or fractional `B` is refused before anything is computed (class
  `dmar_count_invalid`). See *Bootstrap replications* under *Details*
  and
  [`dmar_bootstrap`](https://yelleknek.github.io/DMAR/reference/dmar_bootstrap.md).
  Supplying a count for a method that draws no bootstrap samples gives a
  `dmar_argument_invalid` error.

- seed:

  Optional integer seed for the bootstrap. The default `NULL` uses the
  current state of the random number generator; a supplied seed is set
  internally and the prior state restored on exit.

## Value

A one-row `data.frame` (class
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md))
with columns `weights` (the form used), `kappa`, `se` (asymptotic
standard error), `ci_lower`, `ci_upper`, `z_value`, `p_value` (Wald test
of \\H_0\\: \kappa = 0\\), `N` (number of paired ratings), and
`n_categories` (\\k\\). With a bootstrap interval the result carries the
attributes `B`, `B_used`, `n_dropped`, `B_required`, and
`bootstrap_status` (see *Bootstrap replications* under Details), which
[`dmar_metadata`](https://yelleknek.github.io/DMAR/reference/dmar_metadata.md)
reads.

The per-cell detail behind the coefficient travels with the result as
the `cells` attribute, in the form of Cohen's (1968) Table 1: a
`data.frame` with one row per cell of the confusion matrix giving
`rater_1` and `rater_2` (the cell's categories), `observed_proportion`,
`expected_proportion` (the product of the marginal proportions, the
cell's chance expectation), `weight` (the agreement-scale weight used in
the computation), and, when `weight_scaling = "disagreement"`, the
supplied `disagreement_weight`. Retrieve it with
`attr(result, "cells")`.

In the fitted table, the character `result_id` column identifies the
fitted result for each row.

## Details

For two raters and a confusion matrix \\P\\ of joint proportions (rater
1 \\\times\\ rater 2), the weighted kappa is \$\$\kappa_W =
\frac{p_o^{(W)} - p_e^{(W)}}{1 - p_e^{(W)}}, \quad p_o^{(W)} =
\sum\_{i,j} W\_{ij}\\P\_{ij}, \quad p_e^{(W)} = \sum\_{i,j}
W\_{ij}\\p\_{i.}\\p\_{.j},\$\$ where \\p\_{i.}\\ and \\p\_{.j}\\ are the
row and column marginals. For `weights = "unweighted"` (the diagonal of
\\W\\ is 1, off- diagonal 0) this collapses to Cohen's original
formulation.

**Disagreement scaling.** Cohen (1968, p. 215) develops weighted kappa
by ratio scaling *disagreement*: each cell receives a weight \\v\_{ij}
\ge 0\\, zero on the agreement diagonal, with, for example, a weight of
6 representing twice as much disagreement as 3. The weights are part of
the definition of agreement (and of any hypothesis tested about it), so
they must be fixed before the data are collected. \\\kappa_W\\ is
invariant to multiplying the \\v\_{ij}\\ by any positive constant, and a
disagreement matrix is related to an agreement matrix by \\w\_{ij} = 1 -
v\_{ij}/v\_{\max}\\ (Cohen, 1968, Footnote 3, p. 217), which is the
conversion applied internally when `weight_scaling = "disagreement"`.
Either scaling therefore yields the same \\\kappa_W\\; supply whichever
is more natural.

**Asymmetric weights and validity.** Nothing in \\\kappa_W\\ requires
\\W\_{ij} = W\_{ji}\\. Symmetric weights suit reliability, where the two
sources have equal status; asymmetric weights suit validity, where one
source is a criterion and the other a predictor and the two directions
of a confusion can carry different costs (Cohen, 1968, p. 219). The
examples reproduce Cohen's computer-diagnosis illustration.

**Standard error.** The Fleiss–Cohen–Everitt (1969) asymptotic variance
for weighted kappa is used: \$\$\mathrm{Var}(\hat\kappa_W) =
\frac{1}{N(1 - p_e^{(W)})^2}\Bigl\[\sum\_{i,j} P\_{ij}\bigl(W\_{ij} -
(\bar W\_{i.} + \bar W\_{.j})(1 - \hat\kappa_W)\bigr)^2 -
\bigl(\hat\kappa_W - p_e^{(W)}(1 - \hat\kappa_W)\bigr)^2\Bigr\],\$\$
with \\\bar W\_{i.} = \sum_j W\_{ij}\\p\_{.j}\\ and \\\bar W\_{.j} =
\sum_i W\_{ij}\\p\_{i.}\\. The Wald confidence interval is \\\hat\kappa
\pm z\_{1-\alpha/2}\\\widehat{\mathrm{SE}}\\. Cohen's (1968) own
Formulas 10 and 13 (pp. 216–217) for the standard error of \\\kappa_W\\
preceded this result and were superseded by it; the examples reproduce
his Table 1 (p. 214) arithmetic for the historical record while the
function reports the Fleiss–Cohen–Everitt interval.

**Choice of weights.** Use `"unweighted"` for nominal categories. For
ordinal categories, `"quadratic"` is the most common choice (and
mathematically equivalent to the intraclass correlation under certain
conditions; Fleiss & Cohen, 1973); `"linear"` is also defensible. Cohen
(1968, p. 218) further shows that with equal marginals and
quadratic-pattern disagreement weights, \\\kappa_W\\ equals the
product-moment correlation between the category scores.

**Small samples and the bootstrap.** The Wald interval can have poor
coverage for small \\N\\ or extreme values of \\\hat\kappa\\; a
bootstrap interval is more dependable in those regimes (Blackman &
Koval, 2000). With `ci_method = "percentile"` or `"bca"` the subjects
(the rated pairs) are resampled with replacement `B` times, kappa is
recomputed on each resample with the same categories and weights, and
the interval is read off the bootstrap distribution: the percentile
interval takes the empirical quantiles, and the BCa interval adjusts the
quantile positions for median bias (estimated from the bootstrap
distribution) and for acceleration (estimated from the jackknife),
making it second-order accurate where the percentile interval is
first-order accurate (Efron & Tibshirani, 1993). `table` input is
expanded to the equivalent paired ratings and resampled the same way.
The `se`, `z_value`, and `p_value` columns keep their asymptotic
definitions under every `ci_method`; only the interval changes.
Bootstrap results vary from run to run; supply `seed` for
reproducibility (the RNG state is set locally and the caller's state
restored on exit).

**Bootstrap replications.** The percentile interval reads its limits
from the quantiles of the `B` replicated values of kappa and is run only
when `B` puts at least 10 replications beyond each limit (400 at the 95
percent level); the BCa interval, whose limits move farther into the
tails, only with 50 beyond each nominal limit (2000). A replication in
which kappa is undefined (chance agreement of 1 in the resample, as when
every resampled rating falls in one category) is dropped and counted,
never replaced, and the interval is computed from the rest. The result
records `B` (requested), `B_used` (the number the interval rests on),
`n_dropped`, and `B_required` (the fewest replications a request may ask
for; that count is held to `B`, not to `B_used`) as attributes, with
`bootstrap_status` (`"complete"`, `"dropped"`, `"exploratory"`,
`"insufficient_count"`, or `"insufficient_share"`). One warning of class
`dmar_bootstrap_replications_dropped` states the counts when any
replication was dropped, with a caution when the dropped replications
are at least the 2.5 percent of `B` that lies beyond one limit at the 95
percent level, because they could then decide by themselves where that
limit falls. When more than half were dropped, both limits are `NA`, the
estimate is returned, and the warning has class
`dmar_bootstrap_insufficient`. For the BCa interval the count of 10 is
applied again where the bias correction and the acceleration place the
limits, and when fewer than 10 replications lie beyond one of them no
BCa interval is reported (limits `NA`, the same class, with the two
positions as `positions` and a suggested `B` as `B_suggest`). When kappa
is undefined with some case left out (chance agreement 1), when every
bootstrap estimate falls on one side of the sample estimate, or when the
acceleration is not finite, the BCa interval is refused with an error of
class `dmar_bca_undefined`. `options(dmar.bootstrap_exploratory = TRUE)`
lets a smaller `B` (2 or more) run for a first look or a demonstration;
every such call gives a warning of class `dmar_bootstrap_exploratory`
and the result is not one to report. See
[`dmar_bootstrap`](https://yelleknek.github.io/DMAR/reference/dmar_bootstrap.md)
for the rule and its reasons.

## Coverage When Bootstrap Resamples Fail

Percentile limits use the empirical distribution of the retained
estimates. A bootstrap standard error uses their spread, and a BCa
interval adjusts the percentile positions. Each calculation uses only
the methods offered for the statistic. When all resamples yield an
estimate, all contribute. When a failed fit or undefined estimate is
dropped, the calculation describes the resampling distribution
conditional on obtaining a usable estimate. If failures occur
preferentially for small or large estimates, increasing the number
requested can reduce Monte Carlo error while leaving that selection in
place. The nominal confidence level alone gives no coverage guarantee
for the unconditional target in this case.

For a method that drops failed resamples, more than half of the
requested replications lost for an estimate withholds its interval. At
exactly half, this rule permits an interval. Other requirements of the
selected method can still withhold or change it, as described on its
help page. Inspect the returned counts and warnings along with the
limits.

## References

Blackman, N. J.-M., & Koval, J. J. (2000). Interval estimation for
Cohen's kappa as a measure of agreement. *Statistics in Medicine,
19*(5), 723–741.

Cohen, J. (1960). A coefficient of agreement for nominal scales.
*Educational and Psychological Measurement, 20*(1), 37–46.

Cohen, J. (1968). Weighted kappa: Nominal scale agreement with provision
for scaled disagreement or partial credit. *Psychological Bulletin,
70*(4), 213–220.

Efron, B., & Tibshirani, R. J. (1993). *An introduction to the
bootstrap*. New York, NY: Chapman & Hall/CRC.

Fleiss, J. L., Cohen, J., & Everitt, B. S. (1969). Large sample standard
errors of kappa and weighted kappa. *Psychological Bulletin, 72*(5),
323–327.

Fleiss, J. L., & Cohen, J. (1973). The equivalence of weighted kappa and
the intraclass correlation coefficient as measures of reliability.
*Educational and Psychological Measurement, 33*(3), 613–619.

## See also

[`diagnosis_agreement`](https://yelleknek.github.io/DMAR/reference/diagnosis_agreement.md)
(Cohen's 1968 Table 1 as a data set),
[`fleiss_kappa`](https://yelleknek.github.io/DMAR/reference/fleiss_kappa.md),
[`icc`](https://yelleknek.github.io/DMAR/reference/icc.md)

Other reliability:
[`diagnosis_agreement`](https://yelleknek.github.io/DMAR/reference/diagnosis_agreement.md),
[`fleiss_kappa()`](https://yelleknek.github.io/DMAR/reference/fleiss_kappa.md),
[`icc()`](https://yelleknek.github.io/DMAR/reference/icc.md),
[`reliability()`](https://yelleknek.github.io/DMAR/reference/reliability.md),
[`reliability_H()`](https://yelleknek.github.io/DMAR/reference/reliability_H.md),
[`reliability_alpha()`](https://yelleknek.github.io/DMAR/reference/reliability_alpha.md),
[`reliability_kr20()`](https://yelleknek.github.io/DMAR/reference/reliability_kr20.md),
[`reliability_omega()`](https://yelleknek.github.io/DMAR/reference/reliability_omega.md),
[`reliability_omega_categorical()`](https://yelleknek.github.io/DMAR/reference/reliability_omega_categorical.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# ---------------------------------------------------------------------
# Cohen (1968, Table 1): two judges assign N = 200 cases to three
# diagnostic categories. The table ships as the diagnosis_agreement
# data set in the paper's own layout, Judge B in rows and Judge A in
# columns, carrying Cohen's per-cell disagreement weights, observed
# proportions, and chance-expected proportions.
data(diagnosis_agreement)
tab <- xtabs(frequency ~ judge_b + judge_a, data = diagnosis_agreement)
v <- unclass(xtabs(disagreement_weight ~ judge_b + judge_a,
  data = diagnosis_agreement
))
tab
#>                       judge_a
#> judge_b                Personality disorder Neurosis Psychosis
#>   Personality disorder                   88       14        18
#>   Neurosis                               10       40        10
#>   Psychosis                               2        6        12

# Unweighted kappa, all disagreements equal (Cohen's Formula 4): .492.
cohen_kappa(table = tab)
#>  weights    kappa se    ci_lower ci_upper z_value p_value  N   n_categories
#>  unweighted 0.492 0.051 0.392    0.591    9.637   < 0.0001 200 3           
#>  ci_method
#>  wald     
#> 
#> Confidence level: 95%

# A percentile bootstrap interval for the same table, which expands
# it to its 200 paired ratings and resamples the subjects. The point
# estimate and the asymptotic standard error are unchanged; only the
# interval is read off the bootstrap distribution. B = 2000 keeps the
# example quick; a reported interval deserves the default B = 10000.
cohen_kappa(
  table = tab, ci_method = "percentile", B = 2000,
  seed = 113
)
#>  weights    kappa se    ci_lower ci_upper z_value p_value  N   n_categories
#>  unweighted 0.492 0.051 0.393    0.588    9.637   < 0.0001 200 3           
#>  ci_method 
#>  percentile
#> 
#> Confidence level: 95%
#> 
#> Bootstrap: 2000 replications, 2000 used (0 dropped; at least 400 must be requested)

# Cohen's ratio-scaled disagreement weights: a neurosis-psychosis
# confusion (weight 6) is six times as grave as a personality
# disorder-neurosis confusion (weight 1). Weighted kappa = .348,
# smaller than the unweighted .492: these judges disagree less than
# chance expectation where it matters little and at about the chance
# level where it matters most.
res <- cohen_kappa(
  table = tab, weights = v,
  weight_scaling = "disagreement"
)
res
#>  weights             kappa se    ci_lower ci_upper z_value p_value  N  
#>  custom_disagreement 0.348 0.076 0.200    0.496    4.607   < 0.0001 200
#>  n_categories ci_method
#>  3            wald     
#> 
#> Confidence level: 95%

# The per-cell quantities of Cohen's Table 1 travel with the result:
# observed and chance-expected proportions and both weight scalings.
attr(res, "cells")
#>                rater_1              rater_2 observed_proportion
#> 1 Personality disorder Personality disorder                0.44
#> 2 Personality disorder             Neurosis                0.07
#> 3 Personality disorder            Psychosis                0.09
#> 4             Neurosis Personality disorder                0.05
#> 5             Neurosis             Neurosis                0.20
#> 6             Neurosis            Psychosis                0.05
#> 7            Psychosis Personality disorder                0.01
#> 8            Psychosis             Neurosis                0.03
#> 9            Psychosis            Psychosis                0.06
#>   expected_proportion    weight disagreement_weight
#> 1                0.30 1.0000000                   0
#> 2                0.18 0.8333333                   1
#> 3                0.12 0.5000000                   3
#> 4                0.15 0.8333333                   1
#> 5                0.09 1.0000000                   0
#> 6                0.06 0.0000000                   6
#> 7                0.05 0.5000000                   3
#> 8                0.03 0.0000000                   6
#> 9                0.02 1.0000000                   0

# Interchanging the 6 and 1 weights reverses the story: kappa_w = .574.
v_swap <- v
v_swap[v == 6] <- 1
v_swap[v == 1] <- 6
cohen_kappa(
  table = tab, weights = v_swap,
  weight_scaling = "disagreement"
)
#>  weights             kappa se    ci_lower ci_upper z_value p_value  N  
#>  custom_disagreement 0.574 0.055 0.465    0.682    10.373  < 0.0001 200
#>  n_categories ci_method
#>  3            wald     
#> 
#> Confidence level: 95%

# Cohen's own Table 1 arithmetic (his Formulas 8, 10, and 13),
# computed straight from the data set's per-cell columns and
# reproduced for the historical record. The function reports the
# Fleiss--Cohen--Everitt (1969) standard error, which superseded
# Formulas 10 and 13.
q_o <- with(
  diagnosis_agreement,
  sum(disagreement_weight*observed_proportion)
) # = .90
q_c <- with(
  diagnosis_agreement,
  sum(disagreement_weight*expected_proportion)
) # = 1.38
1 - q_o/q_c # kappa_w = .348   (Formula 8)
#> [1] 0.3478261
v2_o <- with(
  diagnosis_agreement,
  sum((disagreement_weight^2)*observed_proportion)
)
v2_c <- with(
  diagnosis_agreement,
  sum((disagreement_weight^2)*expected_proportion)
)
sqrt((v2_o - q_o^2)/(200*(q_c^2))) # = .0901   (Formula 10)
#> [1] 0.09007104
sqrt((v2_c - q_c^2)/(200*(q_c^2))) # = .0916   (Formula 13)
#> [1] 0.09159718
(1 - q_o/q_c) + c(-1, 1)*qnorm(0.975)*0.0901 # 95% CI [.171, .524]
#> [1] 0.1712333 0.5244188
(1 - q_o/q_c)/0.0916 # z = 3.80, p < .001
#> [1] 3.797228

# Cohen's validity reinterpretation: Judge A is a diagnostic panel
# (the criterion), Judge B a computer diagnosis (the predictor), and
# the weights are asymmetric because the two directions of a
# confusion carry different costs. Oriented to the table's layout
# (rows = Judge B = computer, columns = Judge A = panel), the weights
# printed on p. 219 give sum(v * p_o) = .86,
# sum(v * p_c) = 1.33, kappa_w = .353, with his Formulas 10 and 13
# giving .0887 and .0915. The weighted kappa vignette works this
# example in full.
v_validity <- matrix(
  c(
    0, 1, 4,
    1, 0, 6,
    2, 2, 0
  ),
  nrow = 3, byrow = TRUE
)
cohen_kappa(
  table = tab, weights = v_validity,
  weight_scaling = "disagreement"
)
#>  weights             kappa se    ci_lower ci_upper z_value p_value  N  
#>  custom_disagreement 0.353 0.063 0.231    0.476    5.640   < 0.0001 200
#>  n_categories ci_method
#>  3            wald     
#> 
#> Confidence level: 95%

# ---------------------------------------------------------------------
# Raw rater vectors and ordinal categories (quadratic agreement
# weights, e.g., Likert-style severity).
set.seed(113)
x <- sample(1:5, 100, replace = TRUE)
y <- pmin(pmax(x + sample(-1:1, 100, replace = TRUE), 1), 5)
cohen_kappa(x, y, weights = "quadratic")
#>  weights   kappa se    ci_lower ci_upper z_value p_value  N   n_categories
#>  quadratic 0.850 0.020 0.810    0.890    41.469  < 0.0001 100 5           
#>  ci_method
#>  wald     
#> 
#> Confidence level: 95%
```
