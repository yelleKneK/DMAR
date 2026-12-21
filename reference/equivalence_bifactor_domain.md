# Item-Level Equivalence and Minimal Effects for Bifactor Loadings

Compares a domain loading or its ratio to the item's general loading
with a user-specified symmetric interval. Uses the two-sided confidence
interval convention of Wang et al. (2024). The example requires the
suggested package lavaan.

## Usage

``` r
equivalence_bifactor_domain(
  fit,
  general,
  bound,
  mode = c("loading", "ratio"),
  conf_level = 0.95
)
```

## Arguments

- fit:

  A proper, identified, single-group continuous normal-theory ML
  orthogonal bifactor model. All factor variances must be fixed at one,
  all item loadings freely estimated, and each item must load on the
  general factor and exactly one domain factor.

- general:

  Name of the general factor.

- bound:

  A single positive minimum noteworthy magnitude on the scale specified
  by `mode`. No default is provided.

- mode:

  `"loading"` (Mode I) uses the domain loading in item units per factor
  SD. `"ratio"` (Mode II) uses the signed ratio of the domain loading to
  the general loading for the same item.

- conf_level:

  Confidence level for each two-sided Wald interval, default 0.95.

## Value

A table containing the domain, item, estimate, SE, confidence limits,
bound, decision, and the paper's M-size and E-size. M-size is undefined
when the interval includes zero.

## Details

The method labels an item noteworthy if its entire interval lies outside
the symmetric equivalence bounds, and equivalent if its entire interval
lies inside them. Other items are undetermined. Using a 95 Intervals are
itemwise. No omnibus decision about the presence of an entire domain
follows from this procedure. If all population domain loadings are zero,
the specific factor is unidentified and these Wald approximations do not
have the regular null distribution. In a 15-item simulation at N = 300
and 1000 with an entirely absent domain, only 57–58 of 100 fits were
usable and conditional 95 item coverage was .78–.82. Use this as a
sensitivity analysis.

The Mode II SE uses both loading variances and their covariance. If the
general loading's interval includes zero, that ratio receives no Wald
conclusion. The signs follow the orientation of the supplied fit.

## References

Wang, S., Marcoulides, K. M., Tang, J., & Yuan, K.-H. (2024).
Minimal-effect testing, equivalence testing, and the conventional null
hypothesis testing for the analysis of bi-factor models. *Structural
Equation Modeling, 31*, 802–816.
[doi:10.1080/10705511.2024.2347592](https://doi.org/10.1080/10705511.2024.2347592)

## See also

[`fa_bifactor`](https://yelleknek.github.io/DMAR/reference/fa_bifactor.md),
[`bifactor_indices`](https://yelleknek.github.io/DMAR/reference/bifactor_indices.md)

## Examples

``` r
data <- holzinger_swineford
items <- c(9L, 10L, 12L, 14L, 15L, 17L, 18L, 20L, 21L)
scores <- data[data$school == "Grant-White", items]
names(scores) <- paste0("v", 1:9)
model <- "g =~ v1+v2+v3+v4+v5+v6+v7+v8+v9
          d1 =~ v1+v2+v3
          d2 =~ v4+v5+v6
          d3 =~ v7+v8+v9"
fit <- lavaan::cfa(model, data = scores, orthogonal = TRUE, std.lv = TRUE)
equivalence_bifactor_domain(fit, "g", bound = 0.2)
#>  domain item mode    estimate se    ci_lower ci_upper bound decision     m_size
#>  d1     v1   loading -1.062   2.826 -6.601   4.476    0.200 undetermined <NA>  
#>  d1     v2   loading 0.809    1.098 -1.342   2.961    0.200 undetermined <NA>  
#>  d1     v3   loading 5.446    9.861 -13.882  24.773   0.200 undetermined <NA>  
#>  d2     v4   loading 2.502    0.248 2.016    2.988    0.200 noteworthy   2.016 
#>  d2     v5   loading 3.346    0.346 2.668    4.024    0.200 noteworthy   2.668 
#>  d2     v6   loading 5.606    0.594 4.442    6.769    0.200 noteworthy   4.442 
#>  d3     v7   loading 17.774   2.390 13.090   22.457   0.200 noteworthy   13.090
#>  d3     v8   loading 14.838   2.068 10.785   18.890   0.200 noteworthy   10.785
#>  d3     v9   loading 16.184   3.150 10.011   22.358   0.200 noteworthy   10.011
#>  e_size status 
#>  6.601  regular
#>  2.961  regular
#>  24.773 regular
#>  2.988  regular
#>  4.024  regular
#>  6.769  regular
#>  22.457 regular
#>  18.890 regular
#>  22.358 regular
#> 
#> Confidence level: 95%
```
