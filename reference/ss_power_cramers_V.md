# Sample Size to Detect Cramer's V in an Independence Test

Plan a Pearson chi-square independence test using its large-sample
noncentral chi-square reference.

## Usage

``` r
ss_power_cramers_V(
  V,
  n_rows = 2L,
  n_columns = 2L,
  desired_power = 0.8,
  alpha_level = 0.05
)
```

## Arguments

- V:

  Positive population Cramer's V under the alternative, at most one. For
  a two-by-two table this is the magnitude of phi.

- n_rows, n_columns:

  Numbers of row and column categories.

- desired_power:

  Desired probability of rejecting the null.

- alpha_level:

  Significance level.

## Value

A fitted table with total sample size, achieved power and degrees of
freedom. Sparse expected cell counts can make the planned chi-square
approximation poor.

## Examples

``` r
ss_power_cramers_V(.2, n_rows = 3, n_columns = 2)
#>  term          value
#>  necessary_N   241  
#>  actual_power  0.800
#>  df            2    
#>  V             0.200
#>  n_rows        3    
#>  n_columns     2    
#>  alpha_level   0.050
#>  desired_power 0.800
```
