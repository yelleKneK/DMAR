# Yuen's Test and Confidence Intervals for Trimmed Means

`yuen_t()` compares the trimmed means of two independent groups.
`ci_trimmed_mean()` estimates one trimmed mean, or the difference
between two independently sampled trimmed means. Both accept unequal
amounts of trimming from the lower and upper tails.

## Usage

``` r
yuen_t(
  x,
  y,
  trim = 0.2,
  null_mean_diff = 0,
  alternative = c("two_sided", "less", "greater"),
  conf_level = 0.95
)

ci_trimmed_mean(x, y = NULL, trim = 0.2, conf_level = 0.95)
```

## Arguments

- x, y:

  Numeric vectors of independent observations. Missing values are
  omitted separately in each group. Omit `y` from `ci_trimmed_mean()`
  for a one-sample interval.

- trim:

  A single proportion to remove from each tail (default `0.20`), or two
  proportions in lower, upper order. A named pair can identify the tails
  by `lower` and `upper`. Proportions must be nonnegative and sum to
  less than one across the two tails.

- null_mean_diff:

  Null difference between the population trimmed means, in the direction
  `x` minus `y`. Default zero.

- alternative:

  One of `"two_sided"`, `"less"`, or `"greater"`. A one-sided test
  returns the corresponding one-sided confidence bound.

- conf_level:

  Confidence level. The default is 0.95.

## Value

A `dmar_tbl` with `term` and numeric `value`. Rows give the trimmed mean
or its difference, standard error, degrees of freedom, and interval
limits. The test adds its statistic, null value and p-value. Requested
lower, upper, and total trimming are percentages on the 0 to 100 scale.
Each sample also reports its size, retained size, trimmed mean, observed
counts removed, and actual percentages removed from each tail and in
total.

In the
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
data frame, the character `result_id` column identifies the fitted
result for each row.

## Details

Each group removes the floor of its sample size times the requested
proportion at each tail. Let \\h\\ observations remain out of \\n\\.
Winsorization replaces each trimmed observation by the nearest retained
value. With sample Winsorized variance \\s_W^2\\, the estimated variance
of the trimmed mean is \$\$v = (n-1)s_W^2 / \[h(h-1)\].\$\$ The
one-sample interval uses \\h-1\\ degrees of freedom. For two independent
samples, the standard error is \\\sqrt{v_x+v_y}\\, with
Welch–Satterthwaite degrees of freedom using the retained counts. Zero
trimming gives the usual one-sample or Welch interval. The interval is
centered on the estimate for any specified null value.

Yuen (1974) studied symmetric trimming. Unequal tail proportions use the
same Winsorized variance approximation for the mean between the
specified population quantiles. These intervals are approximate and
assume well-defined trimming quantiles. With heavy trimming or many ties
at a cutoff, the approximation can be poor.

## References

Tukey, J. W., & McLaughlin, D. H. (1963). Less vulnerable confidence and
significance procedures for location based on a single sample:
Trimming/Winsorization 1. *Sankhya, Series A, 25*, 331–352.

Yuen, K. K. (1974). The two-sample trimmed t for unequal population
variances. *Biometrika, 61*, 165–170.
[doi:10.1093/biomet/61.1.165](https://doi.org/10.1093/biomet/61.1.165)

Stigler, S. M. (1973). The asymptotic distribution of the trimmed mean.
*The Annals of Statistics, 1*, 472–477.

## See also

[`welch_t`](https://yelleknek.github.io/DMAR/reference/welch_t.md),
[`smd_trimmed`](https://yelleknek.github.io/DMAR/reference/smd_trimmed.md)

## Examples

``` r
x <- c(1, 2, 4, 5, 6, 8, 9, 12, 20, 45)
y <- c(0, 1, 1, 2, 5, 5, 6, 7, 10, 12, 20)
yuen_t(x, y)
#>  term                         value 
#>  trimmed_mean_difference      2.190 
#>  se                           2.618 
#>  df                           10.772
#>  ci_lower                     -3.587
#>  ci_upper                     7.968 
#>  null_mean_diff               0     
#>  t_value                      0.837 
#>  p_value                      0.4210
#>  percent_trim_requested_lower 20.000
#>  percent_trim_requested_upper 20.000
#>  percent_trim_requested_total 40    
#>  n_x                          10    
#>  n_retained_x                 6     
#>  trimmed_mean_x               7.333 
#>  n_trimmed_lower_x            2     
#>  n_trimmed_upper_x            2     
#>  n_trimmed_total_x            4     
#>  percent_trimmed_lower_x      20    
#>  percent_trimmed_upper_x      20    
#>  percent_trimmed_total_x      40    
#>  n_y                          11    
#>  n_retained_y                 7     
#>  trimmed_mean_y               5.143 
#>  n_trimmed_lower_y            2     
#>  n_trimmed_upper_y            2     
#>  n_trimmed_total_y            4     
#>  percent_trimmed_lower_y      18.182
#>  percent_trimmed_upper_y      18.182
#>  percent_trimmed_total_y      36.364
#> 
#> Confidence level: 95%
ci_trimmed_mean(x, trim = c(lower = 0.10, upper = 0.20))
#>  term                         value 
#>  trimmed_mean                 6.571 
#>  se                           1.849 
#>  df                           6     
#>  ci_lower                     2.047 
#>  ci_upper                     11.096
#>  percent_trim_requested_lower 10.000
#>  percent_trim_requested_upper 20.000
#>  percent_trim_requested_total 30    
#>  n_x                          10    
#>  n_retained_x                 7     
#>  trimmed_mean_x               6.571 
#>  n_trimmed_lower_x            1     
#>  n_trimmed_upper_x            2     
#>  n_trimmed_total_x            3     
#>  percent_trimmed_lower_x      10    
#>  percent_trimmed_upper_x      20    
#>  percent_trimmed_total_x      30    
#> 
#> Confidence level: 95%
ci_trimmed_mean(x, y, trim = 0)
#>  term                         value 
#>  trimmed_mean_difference      4.927 
#>  se                           4.509 
#>  df                           12.292
#>  ci_lower                     -4.871
#>  ci_upper                     14.726
#>  percent_trim_requested_lower 0.000 
#>  percent_trim_requested_upper 0.000 
#>  percent_trim_requested_total 0     
#>  n_x                          10    
#>  n_retained_x                 10    
#>  trimmed_mean_x               11.200
#>  n_trimmed_lower_x            0     
#>  n_trimmed_upper_x            0     
#>  n_trimmed_total_x            0     
#>  percent_trimmed_lower_x      0     
#>  percent_trimmed_upper_x      0     
#>  percent_trimmed_total_x      0     
#>  n_y                          11    
#>  n_retained_y                 11    
#>  trimmed_mean_y               6.273 
#>  n_trimmed_lower_y            0     
#>  n_trimmed_upper_y            0     
#>  n_trimmed_total_y            0     
#>  percent_trimmed_lower_y      0     
#>  percent_trimmed_upper_y      0     
#>  percent_trimmed_total_y      0     
#> 
#> Confidence level: 95%
```
