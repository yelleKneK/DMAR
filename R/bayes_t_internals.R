# =============================================================================
#  Internal numerics for the Bayesian t-test family
# =============================================================================
#
# Shared by bayes_one_sample_t(), bayes_paired_t(), and
# bayes_independent_t(). Nothing here is exported.
#
# The model is the JZS (Jeffreys-Zellner-Siow) setup of Rouder, Speckman,
# Sun, Morey, and Iverson (2009): a Jeffreys prior on the nuisance
# (mean-zero location and variance) and, by default, a Cauchy(0, r) prior
# on the standardized effect delta. Two informed variants are available:
# the Cauchy may be given a nonzero location (Gronau, Ly, and Wagenmakers,
# 2020), or the prior may instead be a normal with a stated mean and
# standard deviation, for the researcher who thinks in prior moments
# (a Cauchy has neither a mean nor a variance, so those beliefs cannot be
# expressed through the Cauchy at all). The two families are linked: a
# Cauchy(mu, r) is exactly a normal prior N(mu, g) whose variance g is
# itself uncertain, g ~ inverse-gamma(1/2, r^2/2), a fact the test suite
# exploits to cross-validate the two code paths against each other. Everything
# reduces to one-dimensional
# integrals against the noncentral t likelihood of the observed t
# statistic:
#
#   p(t | delta) = dt(t; df, ncp = delta * sqrt(n_eff))
#
# computed by .nc_t_density() (R/nc_t_internals.R): R's dt() where it is
# accurate (at most 1,000 df, a noncentrality of at most 37.62, and
# |t| >= .1) and the exact integral elsewhere, where dt() rests on pt()'s
# normal approximation (past 37.62) or loses accuracy to cancellation (near
# t = 0, or with many degrees of freedom).
#
# with n_eff the effective sample size (n for one sample / paired, the
# harmonic-mean-type n1 n2 / (n1 + n2) for two independent samples). The
# Bayes factor BF10 is the ratio of the Cauchy-marginal likelihood to the
# point-null likelihood, and the posterior of delta is proportional to
# likelihood times prior, normalized by quadrature.

# Build and validate the prior on delta from the public arguments.
# Exactly one family: the Cauchy (prior_location, prior_scale), which is
# the JZS default, or the normal (prior_mean, prior_sd). Mixing arguments
# from the two families is an error rather than a guess.
.bayes_t_prior <- function(prior_location = 0, prior_scale = sqrt(2)/2,
                           prior_mean = NULL, prior_sd = NULL,
                           cauchy_args_supplied = FALSE) {
  normal <- !is.null(prior_mean) || !is.null(prior_sd)
  if (normal) {
    if (is.null(prior_mean) || is.null(prior_sd)) {
      .dmar_refuse_argument(
        "The normal prior needs both 'prior_mean' and 'prior_sd'.",
        arg = c("prior_mean", "prior_sd")
      )
    }
    if (cauchy_args_supplied || prior_location != 0) {
      .dmar_refuse_argument(
        c(
          "Specify one prior family: either the Cauchy through ",
          "'prior_location' and 'prior_scale', or the normal through ",
          "'prior_mean' and 'prior_sd', not both."
        ),
        arg = c("prior_location", "prior_scale", "prior_mean")
      )
    }
    for (nm in c("prior_mean", "prior_sd")) {
      v <- get(nm)
      if (!is.numeric(v) || length(v) != 1L || is.na(v)) {
        .dmar_refuse_argument(c(
          "'", nm, "' must be a single non-missing number."
        ), arg = NULL)
      }
    }
    if (prior_sd <= 0) {
      .dmar_refuse_argument("'prior_sd' must be positive.", arg = "prior_sd")
    }
    return(list(
      family = "normal", location = prior_mean, scale = prior_sd,
      dens = function(delta) {
        stats::dnorm(delta, mean = prior_mean, sd = prior_sd)
      }
    ))
  }
  for (nm in c("prior_location", "prior_scale")) {
    v <- get(nm)
    if (!is.numeric(v) || length(v) != 1L || is.na(v)) {
      .dmar_refuse_argument(c(
        "'", nm, "' must be a single non-missing number."
      ), arg = NULL)
    }
  }
  if (prior_scale <= 0) {
    .dmar_refuse_argument(
      "'prior_scale' must be a single positive number.",
      arg = "prior_scale"
    )
  }
  list(
    family = "cauchy", location = prior_location, scale = prior_scale,
    dens = function(delta) {
      stats::dcauchy(delta,
        location = prior_location,
        scale = prior_scale
      )
    }
  )
}

# Marginal likelihood of t under the prior on delta.
#
# `range` is the interval of delta to integrate over. The Bayes factor of
# .bayes_t_table() integrates over the region that .bayes_t_posterior()
# finds to hold all but 1e-12 of the posterior mass in each tail, so the
# marginal is low by at most 2e-12 relative. Over the whole line,
# integrate() can step over a posterior that is narrow and away from 0:
# with t = -3, N = 5,000, and a normal prior with mean .3 and standard
# deviation .01 its marginal over the whole line is 20 percent too large,
# while for the default Cauchy prior the two agree to about 1e-8.
.bayes_t_marginal <- function(t_obs, df, n_eff, prior,
                              range = c(-Inf, Inf)) {
  # .nc_t_density() uses dt() only in the region where it evaluates the density
  # accurately.
  f <- function(delta) {
    .nc_t_density(t_obs, df, delta*sqrt(n_eff))*prior[["dens"]](delta)
  }
  stats::integrate(f,
    lower = range[1L], upper = range[2L],
    rel.tol = 1e-10, subdivisions = 1000L
  )[["value"]]
}

# Cumulative trapezoidal integral of y over the increasing points x, from
# x[1] to each x[i] (0 at x[1]).
.bayes_trapezoid_cum <- function(x, y) {
  c(0, cumsum(diff(x)*(y[-1L] + y[-length(y)])/2))
}

# Posterior summaries of delta on an adaptive grid: normalizing constant,
# mean, median, credible interval, and P(delta > 0).
#
# Two passes. The first locates the posterior mass on a wide grid of 2,001
# points, spanning the sample standardized effect and the prior location
# with generous width so that an informed prior far from the data cannot
# fall off it, together with fine local grids around those two centers
# and their precision-weighted average, scaled by the posterior standard
# deviation of a normal approximation, so that a posterior narrower than
# one step of the wide grid (a large N) is not missed. The second pass
# places 4,001 equally spaced points over the region that holds all but
# 1e-12 of the mass in each tail, so the step is a small fraction of the
# posterior's spread whatever N is (credible intervals hold their mass to
# within about 1e-6 of credible_level, checked against adaptive quadrature).
# Cumulative
# probabilities are trapezoidal, and quantiles and P(delta > 0) are read
# from them by linear interpolation. (A cumulative sum that gives each
# grid point its whole cell, with quantiles at the nearest grid point,
# puts P(delta > 0) below one half at a zero effect with a centered
# prior.)
.bayes_t_posterior <- function(t_obs, df, n_eff, prior,
                               credible_level = 0.95) {
  unnorm <- function(delta) {
    .nc_t_density(t_obs, df, delta*sqrt(n_eff))*prior[["dens"]](delta)
  }
  d_hat <- t_obs/sqrt(n_eff)
  center <- c(d_hat, prior[["location"]])
  # The prior's contribution to the span is capped: with a very diffuse
  # prior the posterior is confined by the likelihood.
  half <- max(
    6/sqrt(n_eff), 4*min(prior[["scale"]], 2),
    2*abs(d_hat), 1
  )
  # The local grids are centered on the two centers and on their
  # precision-weighted average, where a normal approximation puts the
  # posterior when the data and an informative prior disagree.
  s_loc <- 1/sqrt(n_eff + 1/(prior[["scale"]]^2))
  pooled <- (n_eff*d_hat + prior[["location"]]/(prior[["scale"]]^2))*(s_loc^2)
  local <- unlist(lapply(c(center, pooled), function(cn) {
    cn + s_loc*seq(-12, 12, length.out = 241L)
  }))
  g1 <- sort(unique(c(
                      seq(min(center) - half, max(center) + half,
                        length.out = 2001L
                      ), local)))
  c1 <- .bayes_trapezoid_cum(g1, unnorm(g1))
  # When the data and an informative prior are so far apart that their
  # product underflows to 0 everywhere, there is no posterior to compute.
  if (!is.finite(c1[length(c1)]) || c1[length(c1)] <= 0) {
    .dmar_refuse(
      c(
        "The posterior of the standardized effect could not be computed: ",
        "the likelihood of the observed t (", signif(t_obs, 4), ") and the ",
        "prior density are both negligible at every value of the effect, ",
        "so their product is 0 to machine precision. The data and the prior ",
        "disagree too much for this prior; check 'prior_location' and ",
        "'prior_scale' (or 'prior_mean' and 'prior_sd')."
      ),
      "computation_failed"
    )
  }
  c1 <- c1/c1[length(c1)]
  lo <- g1[max(1L, findInterval(1e-12, c1))]
  hi <- g1[min(length(g1), findInterval(1 - 1e-12, c1) + 1L)]

  grid <- seq(lo, hi, length.out = 4001L)
  dens <- unnorm(grid)
  cum <- .bayes_trapezoid_cum(grid, dens)
  Z <- cum[length(cum)]
  dens <- dens/Z
  cdf <- cum/Z

  # The cumulative probability is flat where the density underflows to 0
  # at the ends of the grid; those points are left out of the inverse.
  rising <- c(TRUE, diff(cdf) > 0)
  q_at <- function(p) {
    stats::approx(cdf[rising], grid[rising],
      xout = p,
      rule = 2
    )[["y"]]
  }
  alpha <- 1 - credible_level
  list(
    mean    = .bayes_trapezoid_cum(grid, grid*dens)[length(grid)],
    median  = q_at(0.5),
    lower   = q_at(alpha/2),
    upper   = q_at(1 - alpha/2),
    p_pos   = 1 - stats::approx(grid, cdf, xout = 0, rule = 2)[["y"]],
    grid    = grid,
    density = dens
  )
}

# Assemble the full table common to the three public functions.
# Quantities reported on the standardized (delta) scale plus the raw mean
# (difference) scale via the plug-in s.
.bayes_t_table <- function(t_obs, df, n_eff, s_raw, prior,
                           credible_level, extra_terms, extra_values) {
  post <- .bayes_t_posterior(t_obs, df, n_eff, prior, credible_level)
  m1 <- .bayes_t_marginal(t_obs, df, n_eff, prior,
    range = range(post[["grid"]])
  )
  m0 <- stats::dt(t_obs, df = df)
  bf10 <- m1/m0

  # The prior rows keep one shape across both families: location and
  # scale mean the Cauchy's parameters for the default family and the
  # normal's mean and standard deviation otherwise; the family itself is
  # recorded as an attribute, following the package's rule that
  # non-numeric metadata rides on attributes.
  out <- data.frame(
    term = c(
      "standardized_posterior_median", "standardized_posterior_mean",
      "standardized_credible_lower", "standardized_credible_upper",
      "posterior_probability_effect_positive",
      "unstandardized_posterior_median", "unstandardized_credible_lower",
      "unstandardized_credible_upper",
      "bf_10", "bf_01", "t_value", "df",
      "prior_location", "prior_scale",
      extra_terms
    ),
    value = c(
      post[["median"]], post[["mean"]], post[["lower"]], post[["upper"]],
      post[["p_pos"]],
      post[["median"]]*s_raw, post[["lower"]]*s_raw, post[["upper"]]*s_raw,
      bf10, 1/bf10, t_obs, df,
      prior[["location"]], prior[["scale"]],
      extra_values
    ),
    stringsAsFactors = FALSE
  )
  out[["credible_level"]] <- rep(credible_level, nrow(out))
  out <- .as_dmar_tbl(out)
  attr(out, "credible_level") <- credible_level
  attr(out, "prior_family") <- prior[["family"]]
  # The full posterior of delta, for plotting or for probabilities the
  # summary rows do not report; density integrates to one over the grid
  # by the trapezoidal rule.
  attr(out, "posterior") <- data.frame(
    delta = post[["grid"]],
    density = post[["density"]]
  )
  .dmar_seal_result(out)
}

# Validate a (mean, sd, N) summary triple for the summary-statistics
# entry path shared by the three bayes_*_t() functions. The names of the
# reported arguments follow the caller's vocabulary (mean_1/sd_1/n_1 for
# the independent groups form, mean_diff/sd_diff/N for the paired form),
# so the labels are passed in.
.bayes_t_check_summaries <- function(mean, sd, n,
                                     labels = c("mean", "sd", "N"),
                                     min_n = 2L) {
  vals <- list(mean, sd, n)
  for (i in seq_along(vals)) {
    v <- vals[[i]]
    if (is.null(v) || !is.numeric(v) || length(v) != 1L || is.na(v)) {
      .dmar_refuse_argument(c(
        "'", labels[i], "' must be a single non-missing number ",
        "(all of '", paste(labels, collapse = "', '"),
        "' are required for the summary-statistics form)."
      ), arg = NULL)
    }
  }
  if (sd <= 0) {
    .dmar_refuse_argument(c("'", labels[2], "' must be positive."), arg = NULL)
  }
  if (n < min_n || n != round(n)) {
    .dmar_refuse_argument(c(
      "'", labels[3], "' must be a whole number of at least ",
      min_n, "."
    ), arg = NULL)
  }
  invisible(TRUE)
}

.bayes_t_check_x <- function(x, nm, min_n = 2L) {
  if (!is.numeric(x) || anyNA(x) || length(x) < min_n) {
    .dmar_refuse_argument(c(
      sprintf(
        "'%s' must be a numeric vector with at least %d ",
        nm, min_n
      ), "non-missing values."
    ), arg = nm)
  }
  invisible(TRUE)
}
