# Interval for a Two-Group Treatment Effect With Unequal Covariate Slopes

Estimate the difference between two fitted lines at a selected covariate
value in a randomized experiment. The interval accounts for a normally
distributed random covariate by the sample-variance formulas of Li,
McLouth, and Delaney (2020).

## Usage

``` r
ci_ete(
  data = NULL,
  outcome = NULL,
  treatment = NULL,
  covariate = NULL,
  group_order = NULL,
  covariate_value = c("sample_mean", "mean_minus_sd", "mean_plus_sd", "fixed",
    "known_population_mean"),
  fixed_value = NULL,
  estimate = NULL,
  error_variance = NULL,
  var_Z = NULL,
  n_1 = NULL,
  n_2 = NULL,
  reg_coef_1 = NULL,
  reg_coef_2 = NULL,
  mean_Z = NULL,
  conf_level = 0.95
)
```

## Arguments

- data:

  A data frame for the raw-data analysis.

- outcome, treatment, covariate:

  Names of the numeric outcome, two-group treatment, and numeric
  covariate columns. Complete observations on these three columns are
  used.

- group_order:

  Optional character vector giving two observed group labels. The
  contrast is the first group minus the second. The default uses the
  observed factor levels in their level order.

- covariate_value:

  Use the sample grand mean, one sample SD below or above that mean, a
  prespecified fixed point, or a known population mean. For the last
  case Equation 14 simplifies because the fixed point equals the
  population mean by design. The random sample grand mean and SD give
  the analysis locations for estimating the corresponding population
  effects.

- fixed_value:

  Covariate value for a fixed point or known population mean.

- estimate:

  For summary input, the estimated group 1 minus group 2 effect at the
  selected point. Supply this and the corresponding residual variance,
  covariate variance, group sizes, and slopes.

- error_variance:

  Residual error variance: the population value when
  `type = "population"`, the sample estimate when `type = "sample"`.

- var_Z:

  Variance of the random covariate: population value or sample estimate,
  matching `type`.

- n_1, n_2:

  Sample sizes of the two groups (each must exceed 3; the formulas
  involve \\n - 3\\ in denominators).

- reg_coef_1, reg_coef_2:

  Regression coefficients (slopes) of the covariate in group 1 and group
  2: population values or sample estimates, matching `type`.

- mean_Z:

  Mean of the covariate (population value or sample mean, matching
  `type`). Defaults to 0. Used when `covariate_value = "fixed"`.

- conf_level:

  Nominal confidence level.

## Value

A fitted table with interval limits, the treatment effect, its estimated
standard error, the t statistic, residual df, p-value, covariate
location and group counts.

## Details

Li et al. (2020, p. 933) use an estimated standard error from their
random-covariate formulas and a Student t critical value with N minus
four degrees of freedom. This is an approximate interval. It assumes
independent observations, random assignment, a common normal covariate
distribution, and two linear regressions with equal residual variances
and independent normal errors. At a prespecified fixed value the
variance formula also averages over the random design.

## References

Li, L., McLouth, C. J., & Delaney, H. D. (2020). Analysis of covariance
in randomized experiments with heterogeneity of regression and a random
covariate: The variance of the estimated treatment effect at selected
covariate values. *Multivariate Behavioral Research, 55*, 926–940.
[doi:10.1080/00273171.2019.1693953](https://doi.org/10.1080/00273171.2019.1693953)

## Examples

``` r
ci_ete(pygmalion, "iq_8", "treatment", "iq_pre",
  group_order = c("Bloomer", "Control"),
  covariate_value = "known_population_mean", fixed_value = 100
)
#>  term             value  ci_method         
#>  ci_lower         0.582  random_covariate_t
#>  treatment_effect 4.263  random_covariate_t
#>  ci_upper         7.944  random_covariate_t
#>  se               1.871  random_covariate_t
#>  t_value          2.279  random_covariate_t
#>  df               306    random_covariate_t
#>  p_value          0.0234 random_covariate_t
#>  covariate_point  100    random_covariate_t
#>  n_1              64     random_covariate_t
#>  n_2              246    random_covariate_t
#> 
#> Confidence level: 95%
```
