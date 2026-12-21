# AIPE and Equivalence Planning for an Independent Risk Difference

Find the first equal allocation whose attainable Newcombe interval meets
the specified interval-width or equivalence criterion. Each group count
follows its own binomial distribution.

## Usage

``` r
ss_aipe_prop_diff(
  p_1,
  p_2,
  width,
  conf_level = 0.95,
  assurance = NULL,
  max_n_per_group = 2000L
)

ss_power_equivalence_prop(
  p_1,
  p_2,
  prop_diff_lower = NULL,
  prop_diff_upper = NULL,
  desired_power = 0.8,
  alpha_level = 0.05,
  max_n_per_group = 2000L,
  hypothesis = c("equivalence", "noninferiority", "nonsuperiority")
)
```

## Arguments

- p_1, p_2:

  Planning event probabilities in groups 1 and 2.

- width:

  Target full interval width on the risk-difference scale.

- conf_level:

  Nominal confidence level.

- assurance:

  With `NULL`, require mean width at most `width`. A probability
  strictly between one half and one requires that chance of obtaining a
  full width at most `width`.

- max_n_per_group:

  Largest equal group size to search.

- prop_diff_lower, prop_diff_upper:

  Positive margin distances on the difference scale at most one. One
  supplies the distance for both sides for equivalence planning. With a
  one-sided hypothesis, specify the matching distance.

- desired_power:

  Desired probability of rejecting the null.

- alpha_level:

  Significance level.

- hypothesis:

  For power, require both margins (equivalence), only the lower
  (noninferiority), or only the upper (nonsuperiority).

## Value

A fitted table with necessary per-group and total sample size, plus the
attained mean width, width probability, or equivalence power.

## Details

The calculation sums the independent binomial probabilities of the pairs
of event counts. It starts at one observation per group and checks each
integer through the first attainment, allowing for discreteness. This
can take time for narrow targets. Equivalence power is the probability
the interval at level \\1-2\alpha\\ lies strictly within both
prespecified margins. The binomial model probabilities and nominal
interval are distinct: exact summation of the design probabilities does
not make the Newcombe interval an exact-coverage procedure.

## Examples

``` r
ss_aipe_prop_diff(0.25, 0.40, width = 0.40)
#>  term                  value
#>  necessary_n_per_group 38   
#>  total_N               76   
#>  p_1                   0.250
#>  p_2                   0.400
#>  width                 0.400
#>  expected_width        0.397
#> 
#> Confidence level: 95%
ss_power_equivalence_prop(.35, .35, prop_diff_upper = .20)
#>  term                  value 
#>  necessary_n_per_group 93    
#>  total_N               186   
#>  p_1                   0.350 
#>  p_2                   0.350 
#>  actual_power          0.802 
#>  desired_power         0.800 
#>  prop_diff_lower       -0.200
#>  prop_diff_upper       0.200 
#> 
#> Confidence level: 90%
```
