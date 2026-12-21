# Evaluate Several Prespecified Equivalence or Noninferiority Margins

Evaluate Several Prespecified Equivalence or Noninferiority Margins

## Usage

``` r
equivalence_margins(analysis, margins, ...)
```

## Arguments

- analysis:

  A DMAR equivalence function, such as
  [`equivalence_c`](https://yelleknek.github.io/DMAR/reference/equivalence_c.md),
  [`equivalence_smd`](https://yelleknek.github.io/DMAR/reference/equivalence_smd.md),
  [`equivalence_r`](https://yelleknek.github.io/DMAR/reference/equivalence_r.md),
  [`equivalence_proportion_paired`](https://yelleknek.github.io/DMAR/reference/equivalence_proportion_paired.md),
  or
  [`equivalence_rmsea`](https://yelleknek.github.io/DMAR/reference/equivalence_rmsea.md).

- margins:

  A data frame with a unique nonmissing `margin_id` and one or more
  argument columns for the chosen function's margins. Cells with `NA`
  omit that margin for that row. Each row needs at least one finite
  bound. The scalar analysis determines whether a one-margin call tests
  equivalence or noninferiority.

- ...:

  Named common arguments for the chosen analysis.

## Value

A fitted table retaining the scalar analysis's rows, with the margin
identifier on each row and its verdict where available. Each margin is a
separate prespecified analysis. Intervals and p-values have the scalar
analysis's marginal interpretation.

## Examples

``` r
margins <- data.frame(
  margin_id = c("small", "large"),
  contrast_upper = c(.25, .50)
)
equivalence_margins(equivalence_c, margins,
  contrast = .08,
  se = .08, df_error = 70
)
#>  margin_id verdict    term             value  conf_level
#>  small     Equivalent contrast         0.080  0.900     
#>  small     Equivalent se               0.080  0.900     
#>  small     Equivalent df               70     0.900     
#>  small     Equivalent t_lower          4.125  0.900     
#>  small     Equivalent t_upper          -2.125 0.900     
#>  small     Equivalent p_lower          0.000  0.900     
#>  small     Equivalent p_upper          0.019  0.900     
#>  small     Equivalent p_tost           0.019  0.900     
#>  small     Equivalent p_noninferiority 0.000  0.900     
#>  small     Equivalent ci_lower         -0.053 0.900     
#>  small     Equivalent ci_upper         0.213  0.900     
#>  small     Equivalent contrast_lower   -0.250 0.900     
#>  small     Equivalent contrast_upper   0.250  0.900     
#>  small     Equivalent equivalent       1      0.900     
#>  small     Equivalent noninferior      1      0.900     
#>  small     Equivalent superior         0      0.900     
#>  small     Equivalent inferior         0      0.900     
#>  small     Equivalent nonsuperior      1      0.900     
#>  large     Equivalent contrast         0.080  0.900     
#>  large     Equivalent se               0.080  0.900     
#>  large     Equivalent df               70     0.900     
#>  large     Equivalent t_lower          7.250  0.900     
#>  large     Equivalent t_upper          -5.250 0.900     
#>  large     Equivalent p_lower          0.000  0.900     
#>  large     Equivalent p_upper          0.000  0.900     
#>  large     Equivalent p_tost           0.000  0.900     
#>  large     Equivalent p_noninferiority 0.000  0.900     
#>  large     Equivalent ci_lower         -0.053 0.900     
#>  large     Equivalent ci_upper         0.213  0.900     
#>  large     Equivalent contrast_lower   -0.500 0.900     
#>  large     Equivalent contrast_upper   0.500  0.900     
#>  large     Equivalent equivalent       1      0.900     
#>  large     Equivalent noninferior      1      0.900     
#>  large     Equivalent superior         0      0.900     
#>  large     Equivalent inferior         0      0.900     
#>  large     Equivalent nonsuperior      1      0.900     
#> 
#> Confidence level: 90%
```
