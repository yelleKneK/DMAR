# Critical Values of the Standard Normal Distribution

Critical Values of the Standard Normal Distribution

## Usage

``` r
cv_z(
  alpha_level,
  alternative = "not_equal",
  alpha_lower,
  alpha_upper,
  verbose = TRUE
)
```

## Arguments

- alpha_level:

  Type I error rate (i.e., the false positive rate).

- alternative:

  The type of alternative hypothesis of interest.

- alpha_lower:

  The error rate on the lower (negative) side of the distribution.

- alpha_upper:

  The error rate on the upper (positive) side of the distribution.

- verbose:

  Logical. The default, `TRUE`, returns and prints the tail
  probabilities alongside the values. Use `FALSE` to omit those
  probabilities from the returned table.

## Value

Returns the critical value(s), based on the input specifications, in a
output style.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## See also

Other critical values:
[`cv_bonferroni_f()`](https://yelleknek.github.io/DMAR/reference/cv_bonferroni_f.md),
[`cv_bryant_paulson()`](https://yelleknek.github.io/DMAR/reference/cv_bryant_paulson.md),
[`cv_chisq()`](https://yelleknek.github.io/DMAR/reference/cv_chisq.md),
[`cv_dunnett()`](https://yelleknek.github.io/DMAR/reference/cv_dunnett.md),
[`cv_f()`](https://yelleknek.github.io/DMAR/reference/cv_f.md),
[`cv_scheffe()`](https://yelleknek.github.io/DMAR/reference/cv_scheffe.md),
[`cv_smm()`](https://yelleknek.github.io/DMAR/reference/cv_smm.md),
[`cv_t()`](https://yelleknek.github.io/DMAR/reference/cv_t.md),
[`cv_tukey_hsd()`](https://yelleknek.github.io/DMAR/reference/cv_tukey_hsd.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# A basic call for finding critical values with equal area in the two tails.
cv_z(alpha_level = 0.05)
#>  term     value  area_less area_greater
#>  lower_cv -1.960 0.025     0.975       
#>  upper_cv 1.960  0.975     0.025       

# A basic call for a single-sided confidence interval (for "a greater than"
# alternative hypothesis)
cv_z(alpha_level = 0.05, alternative = "greater")
#>  term     value area_less area_greater
#>  lower_cv -Inf  0.000     1.000       
#>  upper_cv 1.645 0.950     0.050       

# A single-sided confidence interval (for "a greater than" alternative
# hypothesis); simple output.
cv_z(alpha_lower = 0, alpha_upper = 0.05, verbose = FALSE)
#>  term     value
#>  lower_cv -Inf 
#>  upper_cv 1.645

# For a nonsymmetric 95% confidence interval.
cv_z(alpha_lower = 0.01, alpha_upper = 0.04)
#>  term     value  area_less area_greater
#>  lower_cv -2.326 0.010     0.990       
#>  upper_cv 1.751  0.960     0.040       
```
