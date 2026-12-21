# Bayesian One-Sample *t* Analysis

The Bayesian counterpart of the one-sample *t* test. It reports the
posterior distribution of the standardized effect \\\delta = (\mu -
\mu_0)/\sigma\\, where \\\mu_0\\ is `null_mean`, under the default
Jeffreys–Zellner–Siow (JZS) prior, a Cauchy prior on \\\delta\\ with
Jeffreys priors on the nuisance parameters (the variance), summarized by
its median, mean, a credible interval, and the direct probability
statement \\P(\delta \> 0 \mid \mathrm{data})\\. The JZS default Bayes
factor (Rouder, Speckman, Sun, Morey, & Iverson, 2009) is also reported.

## Usage

``` r
bayes_one_sample_t(
  x = NULL,
  null_mean = 0,
  mean = NULL,
  sd = NULL,
  N = NULL,
  prior_location = 0,
  prior_scale = sqrt(2)/2,
  prior_mean = NULL,
  prior_sd = NULL,
  credible_level = 0.95
)
```

## Arguments

- x:

  Numeric vector of observations. Omit to supply summary statistics
  instead.

- null_mean:

  The comparison value for the mean under the point null, \\\mu_0\\ in
  the formulas (and the centering value for \\\delta\\). Defaults to 0.

- mean, sd, N:

  Summary statistics: the sample mean, standard deviation, and total
  sample size. The Bayes factor depends on the data only through the *t*
  statistic and \\N\\, so the summary form is exact, not an
  approximation. Supply either `x` or all three summary values, never
  both. An argument `n` is refused by name, with a condition of class
  `dmar_argument_invalid`, since R would otherwise match it to
  `null_mean` by its leading character and take it as the comparison
  value.

- prior_location:

  Location of the Cauchy prior on \\\delta\\. Defaults to 0, the JZS
  prior; a nonzero value centers the prior on an expected effect
  (Gronau, Ly, & Wagenmakers, 2020).

- prior_scale:

  The way to adjust the prior. It is the scale (width) \\r\\ of the
  Cauchy prior on the standardized effect \\\delta\\ (the JZS prior), so
  a user who wants a more or less informative prior sets `prior_scale`:
  larger values say larger effects are plausible a priori, smaller
  values concentrate the prior near zero. The default \\\sqrt{2}/2
  \approx 0.707\\ is the JZS “medium” prior. Fully custom or subjective
  priors beyond the Cauchy family are not supported by the BayesFactor
  engine.

- prior_mean, prior_sd:

  Mean and standard deviation of a normal prior on \\\delta\\, for prior
  beliefs stated as moments. Supplying them selects the normal prior;
  they cannot be combined with the Cauchy arguments. See the prior
  section of Details.

- credible_level:

  Probability mass of the (central) credible interval. Defaults to 0.95.
  A numeric level must be greater than 0 and less than 1.

## Value

A [`dmar_tbl`](https://yelleknek.github.io/DMAR/reference/dmar_tbl.md)
containing the posterior median, mean and central credible limits of the
standardized population effect \\\delta\\, and the median and limits
rescaled by the sample standard deviation. The row
`posterior_probability_effect_positive` gives the posterior probability
that the population effect is positive. It integrates the posterior for
\\\delta \> 0\\ under the continuous effect model with the chosen prior.
It has the same value on the standardized and original scales. The Bayes
factors `bf_10` and `bf_01` compare the effect model with the point null
separately. The `posterior` attribute contains `delta`, possible values
of the standardized population effect, and their posterior density.

**Specifying the prior.** The default prior on the standardized effect
\\\delta\\ is the JZS Cauchy centered at zero. Its `prior_scale` \\r\\
is not a standard deviation: a Cauchy has no mean and no variance (those
integrals diverge), so beliefs stated as prior moments cannot be
expressed through it. What the scale does fix is the quartiles: half the
prior mass lies within \\\pm r\\ of the location, so the default \\r =
\sqrt{2}/2\\ says a 50 percent prior bet that \\\|\delta\| \< 0.71\\. A
directional prior keeps the Cauchy and moves `prior_location` (Gronau,
Ly, & Wagenmakers, 2020). A researcher who thinks in prior moments
instead sets `prior_mean` and `prior_sd`, which use a normal prior with
exactly those moments; the two families are exclusive.

The families are also linked by an exact identity: a Cauchy with
location \\\mu\\ and scale \\r\\ is a normal prior \\N(\mu, r^2/z^2)\\
whose \\z\\ is standard normal, that is, a normal prior whose variance
you are not sure of. Choosing the Cauchy is therefore choosing a normal
prior with built-in doubt about its own width, which is why its tails
are heavier and its Bayes factors more conservative. A normal matched to
the Cauchy's interquartile range has `prior_sd = 1.4826 * prior_scale`.
The full posterior of \\\delta\\ is returned in the `"posterior"`
attribute as a data frame of `delta` and `density`, so any posterior
probability, not only the reported ones, can be computed from it.

A standardized effect size enters through the summary form directly: an
observed *d* relative to `null_mean = 0` is `mean = d, sd = 1`.

In the fitted table, the character `result_id` column identifies the
fitted result for each row.

## Details

The posterior is a *probability statement* about the parameter given the
model, the prior, and the data, and that is how these functions are
meant to be read. A Bayes factor is a different kind of claim, a
comparison of how well two models predicted the data, and it leans
harder on the prior; it is reported because it may be helpful for some
questions. Neither replaces the estimation-first habits of the rest of
the package;
[`ci_sm`](https://yelleknek.github.io/DMAR/reference/ci_sm.md) and
[`ci_smd`](https://yelleknek.github.io/DMAR/reference/ci_smd.md) remain
the frequentist complements.

With a Jeffreys prior on \\(\mu_0, \sigma^2)\\ and \\\delta \sim
\mathrm{Cauchy}(0, r)\\, all inference flows through the observed *t*
statistic, whose likelihood given \\\delta\\ is noncentral *t* with
noncentrality \\\delta \sqrt{N}\\. The posterior of \\\delta\\ is
computed by quadrature (no Monte Carlo error) and the Bayes factor by
the one-dimensional integral of that likelihood against the Cauchy
prior, the exact JZS form. The noncentral *t* density is exact: R's
[`dt()`](https://rdrr.io/r/stats/TDist.html) is used where it is
accurate, and elsewhere (a noncentrality above 37.62, where it rests on
a normal approximation, more than 1,000 degrees of freedom, or \\\|t\|
\< .1\\, where it loses accuracy to cancellation) the density is
integrated over the sampling distribution of the standard deviation. The
raw-scale rows transform the \\\delta\\ summaries through the sample
standard deviation (a plug-in, as is conventional for reporting).

## References

Gronau, Q. F., Ly, A., & Wagenmakers, E.-J. (2020). Informed Bayesian
t-tests. *The American Statistician, 74*(2), 137–143.
[doi:10.1080/00031305.2018.1562983](https://doi.org/10.1080/00031305.2018.1562983)

Rouder, J. N., Speckman, P. L., Sun, D., Morey, R. D., & Iverson, G.
(2009). Bayesian t tests for accepting and rejecting the null
hypothesis. *Psychonomic Bulletin & Review, 16*(2), 225–237.
[doi:10.3758/PBR.16.2.225](https://doi.org/10.3758/PBR.16.2.225)

Jeffreys, H. (1961). *Theory of probability* (3rd ed.). Oxford
University Press.

Zellner, A., & Siow, A. (1980). Posterior odds ratios for selected
regression hypotheses. In J. M. Bernardo, M. H. DeGroot, D. V. Lindley,
& A. F. M. Smith (Eds.), *Bayesian statistics: Proceedings of the First
International Meeting* (pp. 585–603). University of Valencia Press.

## See also

[`bayes_paired_t`](https://yelleknek.github.io/DMAR/reference/bayes_paired_t.md)
and
[`bayes_independent_t`](https://yelleknek.github.io/DMAR/reference/bayes_independent_t.md)
for the two-sample designs;
[`ci_sm`](https://yelleknek.github.io/DMAR/reference/ci_sm.md) for the
frequentist standardized mean.

Other Bayesian t analyses:
[`bayes_independent_t()`](https://yelleknek.github.io/DMAR/reference/bayes_independent_t.md),
[`bayes_paired_t()`](https://yelleknek.github.io/DMAR/reference/bayes_paired_t.md)

## Author

Ken Kelley <kkelley@nd.edu>

## Examples

``` r
set.seed(113)
x <- rnorm(40, mean = 0.4, sd = 1)
bayes_one_sample_t(x)
#>  term                                  value  credible_level
#>  standardized_posterior_median         0.503  0.950         
#>  standardized_posterior_mean           0.503  0.950         
#>  standardized_credible_lower           0.179  0.950         
#>  standardized_credible_upper           0.833  0.950         
#>  posterior_probability_effect_positive 0.999  0.950         
#>  unstandardized_posterior_median       0.519  0.950         
#>  unstandardized_credible_lower         0.185  0.950         
#>  unstandardized_credible_upper         0.859  0.950         
#>  bf_10                                 19.998 0.950         
#>  bf_01                                 0.050  0.950         
#>  t_value                               3.390  0.950         
#>  df                                    39     0.950         
#>  prior_location                        0      0.950         
#>  prior_scale                           0.707  0.950         
#>  N                                     40     0.950         
#> 
#> Posterior credible level: 95%

# Against a nonzero comparison value, with a wider prior.
bayes_one_sample_t(x, null_mean = 0.1, prior_scale = 1)
#>  term                                  value credible_level
#>  standardized_posterior_median         0.423 0.950         
#>  standardized_posterior_mean           0.423 0.950         
#>  standardized_credible_lower           0.105 0.950         
#>  standardized_credible_upper           0.744 0.950         
#>  posterior_probability_effect_positive 0.995 0.950         
#>  unstandardized_posterior_median       0.436 0.950         
#>  unstandardized_credible_lower         0.108 0.950         
#>  unstandardized_credible_upper         0.768 0.950         
#>  bf_10                                 3.867 0.950         
#>  bf_01                                 0.259 0.950         
#>  t_value                               2.777 0.950         
#>  df                                    39    0.950         
#>  prior_location                        0     0.950         
#>  prior_scale                           1     0.950         
#>  N                                     40    0.950         
#> 
#> Posterior credible level: 95%
```
