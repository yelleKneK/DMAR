# Plot Conditional Effects From a Moderated Mediation Analysis

Draws the conditional effects from a
[`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md)
analysis that declared a `moderator`: for each moderated pathway effect,
the curve tracing how the effect changes over the moderator's range,
with a pointwise confidence band, the probed values marked, a dashed
reference line at zero, and a rug showing where the moderator was
actually observed. The picture answers, at a glance, the questions the
table answers row by row: how large is the effect at any given moderator
value, where (if anywhere) does its interval exclude zero, and over what
part of the moderator's range the data can support either statement.

## Usage

``` r
plot_mediation_mbco(
  x,
  effects = NULL,
  conf_level = NULL,
  D = 10000L,
  from = NULL,
  to = NULL,
  n_grid = 200L,
  show_probe_values = TRUE,
  show_rug = TRUE,
  palette = c("okabe_ito", "tableau"),
  xlab = NULL,
  ylab = NULL,
  title = NULL,
  seed = NULL
)
```

## Arguments

- x:

  A `dmar_mediation_mbco` object returned by
  [`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md)
  with a `moderator`. An object fit without a moderator has no
  conditional effects to draw, and the function says so.

- effects:

  Character vector naming which moderated effects to draw, using the
  base effect names from the result table (e.g., `"indirect_via_m"`,
  `"total_effect"`). Defaults to all moderated effects. Unmoderated
  effects are flat lines and are not drawn.

- conf_level:

  Nominal confidence level for the band. Defaults to the level used when
  the object was fit. A numeric level must be greater than 0 and less
  than 1.

- D:

  Number of Monte Carlo draws behind the band, a single whole number.
  Defaults to 10000, because a draw costs one evaluation of each effect
  and no refit. The limits of the band are quantiles of the draws, so
  the fewest accepted is 400 at a 95 percent level (200 at 0.90, 2000 at
  0.99), 10 draws beyond each limit; a smaller `D` is refused (class
  `dmar_count_invalid`). A draw whose conditional effect is not a finite
  number at a value of the moderator is dropped there and counted; one
  warning (class `dmar_bootstrap_replications_dropped`) says so, and
  where more than half were dropped the band is not drawn (class
  `dmar_bootstrap_insufficient`).
  `options(dmar.bootstrap_exploratory = TRUE)` lets a smaller `D` run,
  with a warning of class `dmar_bootstrap_exploratory`. See
  [`dmar_bootstrap`](https://yelleknek.github.io/DMAR/reference/dmar_bootstrap.md).

- from, to:

  Range of moderator values to draw. Defaults to the observed range of
  the moderator. Values outside the observed range are extrapolation;
  the rug makes that visible.

- n_grid:

  Number of grid points along the moderator at which the curve and band
  are evaluated. Defaults to 200.

- show_probe_values:

  Logical. If `TRUE` (default), mark the probed moderator values (the
  `_at_` rows of the result table) as points on each curve.

- show_rug:

  Logical. If `TRUE` (default), draw a rug of the observed moderator
  values along the horizontal axis.

- palette:

  Character string naming the color palette. Defaults to `"okabe_ito"`,
  base R's colorblind-safe Okabe–Ito palette; `"tableau"` is also
  available.

- xlab, ylab, title:

  Optional axis labels and title. The defaults name the moderator on the
  horizontal axis and describe the vertical axis as the conditional
  effect of `x` on `y`.

- seed:

  Optional integer seed for the Monte Carlo band, used locally (the
  caller's random number generator state is restored on exit). Default
  `NULL` draws the band from the current random number stream, which
  advances that stream.

## Value

A `ggplot2` object. Its data contains one row per effect and grid value
with columns `effect_label`, `w_value`, `estimate`, `band_lower`, and
`band_upper`, so the numbers behind the picture are recoverable from the
object itself. The band limits are `NA` at a value of the moderator
where no interval is formed (see `D`).

## Details

**What is drawn, and where it comes from.** A pathway effect in a model
with interactions is a polynomial in the moderator: a straight line when
the pathway is moderated in one place (its slope is the index of
moderated mediation), a curve when it is moderated in more than one.
[`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md)
derives each polynomial symbolically and stores it with the result, so
this function evaluates the same quantity the table probes, just
everywhere in the moderator's range instead of at two or three values.
The marked points are exactly the table's `_at_` rows.

**The band is pointwise.** At each grid value of the moderator, the band
is a `conf_level` Monte Carlo confidence interval for the conditional
effect at that one value: the path coefficients are drawn from their
joint normal approximation (MacKinnon, Lockwood, & Williams, 2004), each
draw's polynomial is evaluated along the grid, and the band connects the
pointwise quantiles. Read vertically at a single moderator value of
interest, it is an ordinary confidence interval. Read horizontally, the
moderator values where the band crosses zero estimate the Johnson–Neyman
boundaries (Johnson & Neyman, 1936; Preacher, Rucker, & Hayes, 2007),
the values separating "interval excludes zero" from "interval includes
zero". That horizontal reading scans many intervals at once, so the
pointwise band understates the uncertainty of the boundary locations
themselves; treat the crossing points as estimates, not as sharp
cutoffs, and lean on the table's moderation and constancy tests for the
formal question of whether the effect depends on the moderator at all.

**The rug guards against extrapolation.** The curve can be evaluated at
any moderator value, but the data only inform it where the moderator was
observed. The rug shows that support directly; a confident-looking band
in a region with no rug beneath it is arithmetic, not evidence.

**The band and the table may differ slightly.** The band is always Monte
Carlo, whichever `ci_method` the table used. At a probed value, a Monte
Carlo band and a profile likelihood or Wald interval agree closely in
large samples but are not the same construction; small discrepancies
between the band and an `_at_` row's interval are expected, not a
defect.

The plot is an ordinary ggplot2 object, so any further customization
(themes, additional layers, institutional color scales) can be added to
the returned value with `+`.

## Note

Requires ggplot2 (listed in `Suggests`).

## References

Johnson, P. O., & Neyman, J. (1936). Tests of certain linear hypotheses
and their application to some educational problems. *Statistical
Research Memoirs, 1*, 57–93.

MacKinnon, D. P., Lockwood, C. M., & Williams, J. (2004). Confidence
limits for the indirect effect: Distribution of the product and
resampling methods. *Multivariate Behavioral Research, 39*(1), 99–128.
[doi:10.1207/s15327906mbr3901_4](https://doi.org/10.1207/s15327906mbr3901_4)

Preacher, K. J., Rucker, D. D., & Hayes, A. F. (2007). Addressing
moderated mediation hypotheses: Theory, methods, and prescriptions.
*Multivariate Behavioral Research, 42*(1), 185–227.
[doi:10.1080/00273170701341316](https://doi.org/10.1080/00273170701341316)

Tofighi, D., & Kelley, K. (2020). Improved inference in mediation
analysis: Introducing the model-based constrained optimization
procedure. *Psychological Methods, 25*(4), 496–515.
[doi:10.1037/met0000259](https://doi.org/10.1037/met0000259)

## See also

[`mediation_mbco`](https://yelleknek.github.io/DMAR/reference/mediation_mbco.md)
for the analysis this function displays;
[`regions_of_significance`](https://yelleknek.github.io/DMAR/reference/regions_of_significance.md)
for the analogous display for mixed-effects model interactions.

Other plotting:
[`plot_R2()`](https://yelleknek.github.io/DMAR/reference/plot_R2.md),
[`plot_ci()`](https://yelleknek.github.io/DMAR/reference/plot_ci.md),
[`plot_equivalence()`](https://yelleknek.github.io/DMAR/reference/plot_equivalence.md),
[`plot_fa_confirmatory()`](https://yelleknek.github.io/DMAR/reference/plot_fa_confirmatory.md),
[`plot_forest()`](https://yelleknek.github.io/DMAR/reference/plot_forest.md),
[`plot_irt_information()`](https://yelleknek.github.io/DMAR/reference/plot_irt_information.md),
[`plot_randomization_test()`](https://yelleknek.github.io/DMAR/reference/plot_randomization_test.md),
[`plot_regions_of_significance()`](https://yelleknek.github.io/DMAR/reference/plot_regions_of_significance.md),
[`plot_smd()`](https://yelleknek.github.io/DMAR/reference/plot_smd.md),
[`plot_trajectories()`](https://yelleknek.github.io/DMAR/reference/plot_trajectories.md),
[`plot_trajectories_fitted()`](https://yelleknek.github.io/DMAR/reference/plot_trajectories_fitted.md),
[`power_equivalence_md_plot()`](https://yelleknek.github.io/DMAR/reference/power_equivalence_md_plot.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
# First-stage moderated mediation: the effect of x on m depends on
# w, so the indirect effect of x on y through m is a line in w. The
# simulated x reaches y only through m, and the model fit below
# carries no direct path, so the indirect effect is the whole effect
# of x and the picture has one curve.
set.seed(113)
n <- 300
x <- rnorm(n)
w <- rnorm(n)
m <- 0.5*x + 0.3*w + 0.4*x*w + rnorm(n)
y <- 0.5*m + 0.1*w + rnorm(n)
d_mod <- data.frame(x = x, w = w, m = m, y = y)

# Fit with the moderator declared. Every reported row costs its own
# constrained null model fit in OpenMx, so the Wald interval and two
# probe values keep the fit quick; the default probe values are the
# moderator's mean and one standard deviation either side, and the
# curve and its band cover the whole range of w either way.
model_mod <- "
  m ~ x + w + x:w
  y ~ m + w
"
res <- mediation_mbco(model_mod,
  data = d_mod, x = "x", y = "y",
  moderator = "w", ci_method = "wald",
  probe_values = c(low = -1, high = 1)
)

# The band draws D coefficient vectors from their joint normal
# approximation. D = 2000 keeps the example quick; a reported figure
# deserves the default D = 10000. The probed values are marked on
# the curve, and the rug shows where w was observed.
plot_mediation_mbco(res, D = 2000, seed = 113)


# The same curve over a chosen range of w, with a 90% band. The
# 'effects' argument names the pathway to draw; in a model that also
# carries a direct path the total effect is moderated too, and it is
# drawn as a second curve unless 'effects' selects one of them.
plot_mediation_mbco(res,
  effects = "indirect_via_m", from = -2,
  to = 2, conf_level = 0.90, D = 2000, seed = 113
)

```
