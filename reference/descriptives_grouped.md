# Descriptive Statistics Within Observed Groups

Apply
[`descriptives`](https://yelleknek.github.io/DMAR/reference/descriptives.md)
independently in each observed group.

## Usage

``` r
descriptives_grouped(x, by, correlations = FALSE, listwise = FALSE)
```

## Arguments

- x:

  A data frame of grouping and measurement columns.

- by:

  Names of one or more grouping columns. Missing grouping values form
  observed groups of their own. Unused factor levels are omitted.

- correlations, listwise:

  Passed to
  [`descriptives`](https://yelleknek.github.io/DMAR/reference/descriptives.md)
  within each group after the grouping columns are removed.

## Value

A list with a `groups` table of group keys, row counts, and complete
case counts. The `descriptives` table identifies the group for each
variable summary. `correlations` contains the corresponding matrices in
group order when requested.

## Examples

``` r
descriptives_grouped(iris, "Species")$groups
#>      Species group_id  N N_complete
#> 1     setosa        1 50         50
#> 2 versicolor        2 50         50
#> 3  virginica        3 50         50
```
