# Substantive Validity From Judges' Item Assignments

Summarize how often judges assign each item to its intended construct
and how far this proportion exceeds that of its strongest competitor.

## Usage

``` r
substantive_validity(assignments, target, constructs, conf_level = 0.95)
```

## Arguments

- assignments:

  Character matrix or data frame. Rows are items, columns are judges.
  Each nonmissing entry is a construct label.

- target:

  Character vector of intended constructs in item order. If named, its
  names must match the item identifiers and determine order.

- constructs:

  Character vector of all available construct labels, including
  categories with zero observed assignments.

- conf_level:

  Nominal confidence level for each item's intervals.

## Value

One row per item with judge counts, both indices and their limits. An
item with no responding judges has missing estimates and limits.

## Details

The proportion of substantive agreement is the target count divided by
the number of judges responding to the item. The coefficient of
substantive validity subtracts the largest competing count from the
target count before dividing. Missing assignments are omitted per item.

Under independent judges with common category probabilities, the
agreement interval is the exact binomial interval. For the coefficient,
simultaneous Bonferroni binomial limits on the category probabilities
bound the difference between the target and the largest competitor. This
conservative construction accounts for the data-dependent choice of
competitor and for ties. Intervals are per item.

## References

Anderson, J. C., & Gerbing, D. W. (1991). Predicting the performance of
measures in a confirmatory factor analysis with a pretest assessment of
their substantive validities. *Journal of Applied Psychology, 76*,
732–740.
[doi:10.1037/0021-9010.76.5.732](https://doi.org/10.1037/0021-9010.76.5.732)

## See also

[`content_validity_index`](https://yelleknek.github.io/DMAR/reference/content_validity_index.md)

## Examples

``` r
votes <- rbind(item1 = c("A", "B", "A"), item2 = c("B", "B", NA))
substantive_validity(votes, c("A", "B"), c("A", "B"))
#>  item  target N n_missing n_target n_competitor psa   psa_ci_lower psa_ci_upper
#>  item1 A      3 0         2        1            0.667 0.094        0.992       
#>  item2 B      2 1         2        0            1.000 0.158        1.000       
#>  csv   csv_ci_lower csv_ci_upper
#>  0.333 -0.868       0.992       
#>  1.000 -0.776       1.000       
#> 
#> Confidence level: 95%
```
