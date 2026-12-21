# Equivalence and Noninferiority for Independent Event Probabilities

Compare the Newcombe confidence interval for the risk difference (group
1 minus group 2) with prespecified margins.

## Usage

``` r
equivalence_proportion(
  counts = NULL,
  successes = NULL,
  n_per_group = NULL,
  prop_diff_lower = NULL,
  prop_diff_upper = NULL,
  alpha_level = 0.05
)
```

## Arguments

- counts:

  A two-by-two frequency table. Rows are groups 1 and 2, columns are
  events and non-events, in that order.

- successes, n_per_group:

  Alternatively, two event counts and two positive group sizes, supplied
  in group order.

- prop_diff_lower, prop_diff_upper:

  Positive distances of the lower and upper bounds from zero. An upper
  bound alone gives symmetric margins. A lower bound alone requests only
  noninferiority, with upper-margin and equivalence results missing.
  Both distances must be at most one.

- alpha_level:

  One-sided significance level for each comparison.

## Value

A fitted table reporting the interval, risk difference, signed margins
and five decisions, coded as zero or one.

## Details

Equivalence requires the full interval at confidence level \\1-2\alpha\\
to lie strictly between the two bounds. A lower confidence limit
exceeding the negative margin establishes noninferiority. An upper limit
below the positive margin establishes nonsuperiority. An interval
entirely above the positive margin or below the negative margin
establishes superiority or inferiority. Group 1 is favored by higher
event probabilities under these labels.

## References

Newcombe, R. G. (1998). Interval estimation for the difference between
independent proportions: Comparison of eleven methods. *Statistics in
Medicine, 17*, 873–890.

## Examples

``` r
equivalence_proportion(successes = c(25, 24), n_per_group = c(100, 100),
                       prop_diff_upper = 0.15)
#>  term            value 
#>  ci_lower        -0.090
#>  risk_difference 0.010 
#>  ci_upper        0.110 
#>  prop_diff_lower -0.150
#>  prop_diff_upper 0.150 
#>  equivalent      1     
#>  noninferior     1     
#>  nonsuperior     1     
#>  superior        0     
#>  inferior        0     
#> 
#> Confidence level: 90%
```
