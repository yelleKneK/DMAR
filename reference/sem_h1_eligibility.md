# Screen a Fitted Model for Unrestricted Normal Moments

Check the unrestricted normal model (H1) used by the FIML or two-stage
analysis of continuous variables. Uses the same observed-data and
auxiliary-row checks as
[`sem_fit_measures`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md).
No fit indices or their confidence limits are computed. A passed screen
is a statement about the checks performed. It does not establish that
the maximum exists, is unique, or was reached. With fixed predictors the
screen covers response variables only. The example requires the
suggested package lavaan.

## Usage

``` r
sem_h1_eligibility(fit)
```

## Arguments

- fit:

  A converged, admissible frequentist lavaan fit.

## Value

A one-row
[`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md).
`eligible` is logical for a supported screen and `NA` when the screen
does not apply. `reason` is `"passed_screen"`, `"h1_unavailable"`,
`"two_stage_rows_unavailable"` or `"not_applicable"`. `message` explains
the classification. The two unavailable reasons correspond to the
refusal codes of
[`sem_fit_measures()`](https://yelleknek.github.io/DMAR/reference/sem_fit_measures.md).

## Examples

``` r
fit <- lavaan::cfa("visual =~ x1 + x2 + x3",
  data = lavaan::HolzingerSwineford1939, missing = "ml"
)
sem_h1_eligibility(fit)
#>  term            eligible reason       
#>  unrestricted_h1 TRUE     passed_screen
#>  message                                                            
#>  The observed-data screen found no obstacle to unrestricted moments.
```
