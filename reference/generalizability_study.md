# Generalizability and Decision Studies for Persons, Items and Raters

Estimate the components of a fully crossed random-effects design and
evaluate relative and absolute decisions for specified assessment
lengths.

## Usage

``` r
generalizability_study(
  scores,
  n_items = dim(scores)[2L],
  n_raters = dim(scores)[3L],
  conf_level = 0.95
)
```

## Arguments

- scores:

  Numeric array with dimensions person, item and rater, in that order.
  Each cell contains one complete score. Both facets are random.

- n_items, n_raters:

  Positive integers for the decision study. Defaults use the
  corresponding observed facet sizes. Supply equal-length vectors to
  compare several proposed designs.

- conf_level:

  Simultaneous confidence level for the Gaussian model.

## Value

A list with variance components and simultaneous bounds, the stratum
mean squares and degrees of freedom, and a decision-study table.

## Details

With one score per cell the three-way interaction and measurement error
are inseparable. The seven balanced ANOVA mean squares give seven
method-of-moments variance components. The point estimates retain their
signs. A negative estimated component is reported and needs
interpretation. Person-by-item, person-by-rater and residual error
determine the relative coefficient. Absolute decisions also include item
severity, rater severity and the item-by-rater interaction.

Under independent Gaussian random effects, the orthogonal stratum mean
squares are independent scaled chi-squares. Simultaneous intervals for
their expectations use a Sidak adjustment over seven strata. Linear
interval arithmetic propagates these bounds through the expected mean
squares. Nonnegative component bounds then give conservative joint
bounds for both coefficients. This construction may give wide intervals
when few raters or items are observed. A signed moment estimate that
gives a negative error variance or a coefficient outside its parameter
space yields an unavailable coefficient.

## References

Brennan, R. L. (2001). *Generalizability theory*. Springer.
[doi:10.1007/978-1-4757-3456-0](https://doi.org/10.1007/978-1-4757-3456-0)

## Examples

``` r
set.seed(4)
x <- array(rnorm(40*6*3), c(40, 6, 3))
x <- sweep(x, 1, rnorm(40), "+")
generalizability_study(x, n_items = c(6, 12), n_raters = c(3, 3))
#> Warning: Inspect the signed variance components and simultaneous bounds before interpreting this study.
#> $components
#>      component     estimate  ci_lower   ci_upper
#> 1       person  0.999395685 0.5033662 2.10354344
#> 2         item -0.008691143 0.0000000 0.01363947
#> 3        rater -0.003177187 0.0000000 0.39540187
#> 4  person_item  0.019330683 0.0000000 0.17920234
#> 5 person_rater  0.000348411 0.0000000 0.11851567
#> 6   item_rater  0.004799704 0.0000000 0.11946206
#> 7     residual  0.915218424 0.7609618 1.11821646
#> 
#> $decisions
#>   n_items n_raters decision      error coefficient  ci_lower  ci_upper
#> 1       6        3 relative 0.05418339   0.9485721 0.7928755 0.9802986
#> 2       6        3 absolute 0.05194245   0.9505940 0.6490255 0.9802986
#> 3      12        3 relative 0.02714976   0.9735523 0.8548053 0.9900513
#> 4      12        3 absolute 0.02549976   0.9751196 0.6941813 0.9900513
#> 
#> $strata
#>        stratum  df mean_square expected_ms_lower expected_ms_upper
#> 1       person  39  18.9644233       11.07025491         38.117079
#> 2         item   5   0.1222615        0.03494151          1.696013
#> 3        rater   2   0.3467721        0.06178112         94.821745
#> 4  person_item 195   0.9732105        0.75274758          1.298569
#> 5 person_rater  78   0.9173089        0.61876628          1.472056
#> 6   item_rater  10   1.1072066        0.42474550          5.539444
#> 7     residual 390   0.9152184        0.76096176          1.118216
#> 
#> $sample_sizes
#> persons   items  raters 
#>      40       6       3 
#> 
#> $conf_level
#> [1] 0.95
#> 
```
