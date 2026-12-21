# Compare Measurement Loadings Before and After Adding Structural Paths

Fits a correlated-factor measurement model and a simultaneous structural
equation model. Both models use the same indicators and cases. Reports
the simultaneous minus measurement-only fully standardized loading for
each indicator, oriented toward the first item in its factor.

## Usage

``` r
sem_loading_drift(
  data,
  factors,
  structural,
  ci_method = c("none", "percentile"),
  B = 1000L,
  conf_level = 0.95,
  seed = NULL,
  progress = NULL
)
```

## Arguments

- data:

  Data frame of independent cases and continuous variables.

- factors:

  Named list of disjoint indicator sets as in
  [`fa_compare_loadings`](https://yelleknek.github.io/DMAR/reference/fa_compare_loadings.md).

- structural:

  Model string containing structural regressions and covariances among
  the factors and any distinct observed variables. At least one
  regression is required. All structural observations are analyzed as
  random variables. Measurement equations come from `factors`.

- ci_method:

  Use `"none"` for point estimates or `"percentile"` for paired
  case-bootstrap intervals for simultaneous minus measurement-only
  loadings.

- B:

  Number of attempted bootstrap resamples. Default 1000.

- conf_level:

  Nominal confidence level. Default 0.95.

- seed:

  Optional whole-number seed. A supplied seed preserves the caller's
  random number stream.

- progress:

  Optional callback accepting attempted and requested counts. Returning
  `FALSE` raises `dmar_bootstrap_cancelled`.

## Value

A list with the per-item `loadings`, observed `fits`, common original
`rows_used`, and `bootstrap` attempt, usable and failed counts,
including the failure reason for each draw.

## Details

Each model uses normal-theory ML on cases complete across all selected
indicators and observed structural variables. The correlated
measurement-only model omits the observed structural variables. Each
bootstrap draw refits both models on the same sampled rows. Intervals
are pointwise percentiles among draws with two admissible solutions. A
difference describes sensitivity to the added structural model. It
cannot identify a particular incorrect path or measurement item.

## References

Burt, R. S. (1976). Interpretational confounding of unobserved variables
in structural equation models. *Sociological Methods & Research, 5*,
3–52.
[doi:10.1177/004912417600500101](https://doi.org/10.1177/004912417600500101)

## Examples

``` r
f <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6))
sem_loading_drift(lavaan::HolzingerSwineford1939, f, "ageyr ~ visual")
#> $loadings
#>    factor item measurement simultaneous    difference ci_lower ci_upper
#> 1  visual   x1   0.7778857    0.7796581  1.772414e-03       NA       NA
#> 2  visual   x2   0.4311030    0.4284781 -2.624913e-03       NA       NA
#> 3  visual   x3   0.5684471    0.5617011 -6.746083e-03       NA       NA
#> 4 textual   x4   0.8523434    0.8524703  1.269564e-04       NA       NA
#> 5 textual   x5   0.8542099    0.8540943 -1.155134e-04       NA       NA
#> 6 textual   x6   0.8380666    0.8380484 -1.820099e-05       NA       NA
#> 
#> $fits
#> $fits$measurement
#> lavaan 0.7-4 ended normally after 18 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        13
#> 
#>   Number of observations                           301
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                24.361
#>   Degrees of freedom                                 8
#>   P-value (Chi-square)                           0.002
#> 
#> $fits$simultaneous
#> lavaan 0.7-4 ended normally after 20 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        15
#> 
#>   Number of observations                           301
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                40.145
#>   Degrees of freedom                                13
#>   P-value (Chi-square)                           0.000
#> 
#> 
#> $rows_used
#>   [1]   1   2   3   4   5   6   7   8   9  10  11  12  13  14  15  16  17  18
#>  [19]  19  20  21  22  23  24  25  26  27  28  29  30  31  32  33  34  35  36
#>  [37]  37  38  39  40  41  42  43  44  45  46  47  48  49  50  51  52  53  54
#>  [55]  55  56  57  58  59  60  61  62  63  64  65  66  67  68  69  70  71  72
#>  [73]  73  74  75  76  77  78  79  80  81  82  83  84  85  86  87  88  89  90
#>  [91]  91  92  93  94  95  96  97  98  99 100 101 102 103 104 105 106 107 108
#> [109] 109 110 111 112 113 114 115 116 117 118 119 120 121 122 123 124 125 126
#> [127] 127 128 129 130 131 132 133 134 135 136 137 138 139 140 141 142 143 144
#> [145] 145 146 147 148 149 150 151 152 153 154 155 156 157 158 159 160 161 162
#> [163] 163 164 165 166 167 168 169 170 171 172 173 174 175 176 177 178 179 180
#> [181] 181 182 183 184 185 186 187 188 189 190 191 192 193 194 195 196 197 198
#> [199] 199 200 201 202 203 204 205 206 207 208 209 210 211 212 213 214 215 216
#> [217] 217 218 219 220 221 222 223 224 225 226 227 228 229 230 231 232 233 234
#> [235] 235 236 237 238 239 240 241 242 243 244 245 246 247 248 249 250 251 252
#> [253] 253 254 255 256 257 258 259 260 261 262 263 264 265 266 267 268 269 270
#> [271] 271 272 273 274 275 276 277 278 279 280 281 282 283 284 285 286 287 288
#> [289] 289 290 291 292 293 294 295 296 297 298 299 300 301
#> 
#> $bootstrap
#> $bootstrap$attempted
#> [1] 0
#> 
#> $bootstrap$usable
#> [1] 0
#> 
#> $bootstrap$dropped
#> [1] 0
#> 
#> $bootstrap$verdict
#> NULL
#> 
#> $bootstrap$failures
#> [1] attempt reason 
#> <0 rows> (or 0-length row.names)
#> 
#> 
#> $conf_level
#> [1] 0.95
#> 
#> $ci_method
#> [1] "none"
#> 
```
