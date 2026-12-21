# Meta-Analysis of Independent Study Ratio Effects

Pool log risk ratios, odds ratios, hazard ratios, or response ratios
with the same estimator and interval calculations as
[`meta_es`](https://yelleknek.github.io/DMAR/reference/meta_es.md).

## Usage

``` r
meta_ratio(
  log_ratio,
  variance,
  measure = c("risk_ratio", "odds_ratio", "hazard_ratio", "response_ratio"),
  method = c("reml", "pm", "dl", "fe"),
  hartung_knapp = TRUE,
  conf_level = 0.95
)
```

## Arguments

- log_ratio:

  The natural logarithm of each study's ratio effect. Use the same
  effect definition and direction in every study.

- variance:

  Sampling variances on the natural log ratio scale.

- measure:

  Ratio measure common to the supplied studies.

- method, hartung_knapp, conf_level:

  Passed to
  [`meta_es`](https://yelleknek.github.io/DMAR/reference/meta_es.md).

## Value

The fitted table described by
[`meta_es`](https://yelleknek.github.io/DMAR/reference/meta_es.md), with
the ratio measure and estimation scale recorded as attributes.

## Details

Estimates and confidence and prediction limits are exponentiated. The
standard error and heterogeneity parameters remain on the log scale. The
test of a zero mean log ratio tests a ratio of one. With random effects
the back-transformed average is a geometric mean.

## Examples

``` r
meta_ratio(log(c(1.2, 1.5, 0.9)), c(0.03, 0.05, 0.04), "risk_ratio")
#>  term             value 
#>  estimate         1.162 
#>  se               0.141 
#>  test_statistic   1.066 
#>  p_value          0.3982
#>  ci_lower         0.634 
#>  ci_upper         2.132 
#>  prediction_lower 0.104 
#>  prediction_upper 13.038
#>  tau2             0.016 
#>  tau2_ci_lower    0.000 
#>  tau2_ci_upper    2.546 
#>  tau              0.128 
#>  I2               29.410
#>  I2_ci_lower      0.000 
#>  I2_ci_upper      98.485
#>  H2               1.417 
#>  Q                2.970 
#>  Q_df             2     
#>  Q_p              0.2265
#>  n_studies        3     
#> 
#> Confidence level: 95%
#> 
#> test_statistic: referred to Student's t on 2 df (Hartung-Knapp adjustment)
```
