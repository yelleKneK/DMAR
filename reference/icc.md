# Intraclass Correlation Coefficients With Confidence Intervals

Computes one or more of the six standard intraclass correlation
coefficients (ICC) of Shrout and Fleiss (1979) for an \\n \times k\\
matrix of ratings (rows = subjects, columns = raters/measurements),
along with the *F*-distribution-based confidence interval for each.

## Usage

``` r
icc(x, type = "ICC(2,1)", conf_level = 0.95)
```

## Arguments

- x:

  An \\n \times k\\ numeric matrix or `data.frame`: each row is a
  subject (target) and each column is a rater (or repeated measurement).
  Missing values are not supported; remove or impute first. SPSS
  user-defined missing values, which `haven::read_sav(user_na = TRUE)`
  keeps as values of a `haven_labelled_spss` column, are missing values
  too (as SPSS and haven's [`is.na()`](https://rdrr.io/r/base/NA.html)
  treat them), so a column carrying them is refused in the same way
  rather than analyzed as ratings.

- type:

  Which ICC variant(s) to return. Aliases include `"1"`, `"2"`, `"3"`
  (single rater versions of types 1, 2, 3) and `"1k"`, `"2k"`, `"3k"`
  (average-of-\\k\\-raters versions). The full names `"ICC(1,1)"`,
  `"ICC(2,1)"`, `"ICC(3,1)"`, `"ICC(1,k)"`, `"ICC(2,k)"`, `"ICC(3,k)"`
  are also accepted, as is `"all"`. Vectors are accepted; a row is
  returned for each type.

- conf_level:

  Nominal confidence level for the interval (default `0.95`). A numeric
  level must be greater than 0 and less than 1.

## Value

A `data.frame` (class
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md))
with one row per requested ICC type and columns `type`, `value` (point
estimate), `ci_lower`, `ci_upper`, `F_value`, `df_1`, `df_2`, and
`p_value` (for the implicit null \\H_0\\: \mathrm{ICC} = 0\\). `F_value`
is `Inf` and `p_value` 0 when the error mean square is 0 (see Details).

In the fitted table, the character `result_id` column identifies the
fitted result for each row.

## Details

The six variants follow Shrout and Fleiss's (1979) classification:

- `ICC(1,1)`: one-way random model, single rater. Each subject is rated
  by a different (random) rater; appropriate when raters are not crossed
  with subjects.

- `ICC(1,k)`: one-way random model, average of \\k\\ raters.

- `ICC(2,1)`: two-way random model, single rater, absolute agreement.
  Subjects \\\times\\ raters fully crossed; both effects random.

- `ICC(2,k)`: two-way random model, average of \\k\\ raters, absolute
  agreement.

- `ICC(3,1)`: two-way mixed model, single rater, consistency. Raters are
  fixed (the only ones of interest); rates differences in mean across
  raters are not penalized.

- `ICC(3,k)`: two-way mixed model, average of \\k\\ raters, consistency.

Confidence intervals follow the *F*-distribution-based formulas of
Shrout and Fleiss (1979, pp.\\ 425–426); the `ICC(2,1)` interval uses
their asymmetric approximate-*df* formulation.

Each sum of squares is formed from its own deviations (the residuals of
the additive subjects-by-raters model for the residual, the deviations
from each subject's mean for the within-subject term), so none is
negative. When the ratings have no error variation, the error mean
square of a coefficient is 0: the residual mean square of the two-way
model when each rating is the sum of a subject effect and a rater
effect, and the within-subject mean square as well when every rater
gives each subject the same rating. A set of deviations is taken as 0
when none is larger than 64 machine epsilons of the largest absolute
rating, the size of the rounding error in forming them, which does not
change with the units of the ratings. The coefficients that rest on that
mean square are then reported at their limits as it goes to 0, with a
warning of class `dmar_error_variance_zero` that names them: the *F*
statistic is `Inf` and its *p*-value 0, the consistency coefficients
(and, with identical ratings, the one-way coefficients) are 1 with the
interval \[1, 1\], and the absolute-agreement coefficients `ICC(2,1)`
and `ICC(2,k)` keep the penalty for differences among the raters' means,
with Shrout and Fleiss's approximate degrees of freedom at their limit,
\\k - 1\\. The intervals assume an error variance above 0, which such
ratings cannot estimate, so the warning says so. Ratings with no
variation among subjects (every row with the same mean) define no
intraclass correlation and are refused.

## References

Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: Uses in
assessing rater reliability. *Psychological Bulletin, 86*(2), 420–428.

McGraw, K. O., & Wong, S. P. (1996). Forming inferences about some
intraclass correlation coefficients. *Psychological Methods, 1*(1),
30–46.
[doi:10.1037/1082-989X.1.1.30](https://doi.org/10.1037/1082-989X.1.1.30)

## See also

[`ci_r`](https://yelleknek.github.io/DMAR/reference/ci_correlation.md),
[`descriptives`](https://yelleknek.github.io/DMAR/reference/descriptives.md)

Other reliability:
[`cohen_kappa()`](https://yelleknek.github.io/DMAR/reference/cohen_kappa.md),
[`diagnosis_agreement`](https://yelleknek.github.io/DMAR/reference/diagnosis_agreement.md),
[`fleiss_kappa()`](https://yelleknek.github.io/DMAR/reference/fleiss_kappa.md),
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
# Shrout & Fleiss (1979), Table 1: 4 raters, 6 targets.
shrout_fleiss <- matrix(
  c(
    9, 2, 5, 8,
    6, 1, 3, 2,
    8, 4, 6, 8,
    7, 1, 2, 6,
    10, 5, 6, 9,
    6, 2, 4, 7
  ),
  nrow = 6, byrow = TRUE,
  dimnames = list(
    paste0("Target_", 1:6),
    paste0("Judge_", 1:4)
  )
)

icc(shrout_fleiss, type = "all")
#>  type     value ci_lower ci_upper F_value df_1 df_2 p_value
#>  ICC(1,1) 0.166 -0.133   0.723    1.795   5    18   0.1648 
#>  ICC(2,1) 0.290 0.019    0.761    11.027  5    15   0.0001 
#>  ICC(3,1) 0.715 0.342    0.946    11.027  5    15   0.0001 
#>  ICC(1,k) 0.443 -0.884   0.912    1.795   5    18   0.1648 
#>  ICC(2,k) 0.620 0.071    0.927    11.027  5    15   0.0001 
#>  ICC(3,k) 0.909 0.676    0.986    11.027  5    15   0.0001 
#> 
#> Confidence level: 95%

# Just the two-way mixed-model single-rater consistency ICC:
icc(shrout_fleiss, type = "ICC(3,1)")
#>  type     value ci_lower ci_upper F_value df_1 df_2 p_value
#>  ICC(3,1) 0.715 0.342    0.946    11.027  5    15   0.0001 
#> 
#> Confidence level: 95%
```
