v <- function(tab, t) {
  read_test_field(tab, "value")[read_test_field(
    tab,
    "term"
  ) == t]
}

test_that(
  "bayes_one_sample_t() returns the documented schema with coherent values",
  {
    withr::local_seed(113)
    x <- rnorm(40, 0.4, 1)
    res <- bayes_one_sample_t(x)
    expect_s3_class(res, "dmar_tbl")
    expect_true(all(c(
      "standardized_posterior_median", "standardized_posterior_mean",
      "standardized_credible_lower", "standardized_credible_upper",
      "posterior_probability_effect_positive",
      "unstandardized_posterior_median", "bf_10", "bf_01", "t_value", "df",
      "prior_scale", "N"
    ) %in% res$term))
    # Coherence: median inside the credible interval, bf_01 = 1/bf_10,
    # the posterior shrinks the sample effect toward zero, and the raw rows
    # are the delta rows times the sample SD.
    expect_gt(v(res, "standardized_posterior_median"), v(
      res,
      "standardized_credible_lower"
    ))
    expect_lt(v(res, "standardized_posterior_median"), v(
      res,
      "standardized_credible_upper"
    ))
    expect_equal(v(res, "bf_01"), 1/v(res, "bf_10"))
    d_hat <- v(res, "t_value")/sqrt(v(res, "N"))
    expect_lt(abs(v(res, "standardized_posterior_median")), abs(d_hat))
    expect_equal(
      v(res, "unstandardized_posterior_median"),
      v(res, "standardized_posterior_median")*sd(x)
    )
    expect_gt(v(res, "posterior_probability_effect_positive"), 0.5)
  }
)

test_that(
  "the JZS Bayes factor matches pinned ttestBF values in all three designs",
  {
    withr::local_seed(113)
    x <- rnorm(35, 0.3, 1)
    y <- rnorm(40, 0, 1)

    # Pinned from BayesFactor::ttestBF (BayesFactor 0.9.12.4.8).
    bf_one <- 2.997079992617161
    expect_equal(v(bayes_one_sample_t(x), "bf_10"), bf_one, tolerance = 1e-4)

    bf_two <- 0.6494000559300029
    expect_equal(v(bayes_independent_t(x, y), "bf_10"), bf_two,
      tolerance = 1e-4
    )

    y2 <- x + rnorm(35, 0.2, 0.8)
    bf_pair <- 0.3103826542565354
    expect_equal(v(bayes_paired_t(y2, x), "bf_10"), bf_pair, tolerance = 1e-4)
  }
)

test_that(
  "the posterior summaries match pinned MCMC values within Monte Carlo error",
  {
    withr::local_seed(113)
    x <- rnorm(50, 0.5, 1)
    res <- bayes_one_sample_t(x)
    # Pinned from 40000 draws of BayesFactor::posterior under the seed above
    # (BayesFactor 0.9.12.4.8).
    expect_equal(v(res, "standardized_posterior_median"), 0.6501664738341795,
      tolerance = 2e-2
    )
    expect_equal(v(res, "standardized_posterior_mean"), 0.6518518146352267,
      tolerance = 2e-2
    )
    expect_equal(v(res, "standardized_credible_lower"), 0.3500982113270965,
      tolerance = 4e-2
    )
    expect_equal(v(res, "standardized_credible_upper"), 0.962897091299841,
      tolerance = 4e-2
    )
    expect_equal(v(res, "posterior_probability_effect_positive"), 1,
      tolerance = 1e-2
    )
  }
)

test_that("the prior scale behaves as it should", {
  skip_on_cran() # The extended validation grid runs in the full local suite.
  withr::local_seed(113)
  x <- rnorm(25, 0.2, 1)
  med <- bayes_one_sample_t(x, prior_scale = sqrt(2)/2)
  wide <- bayes_one_sample_t(x, prior_scale = 2)
  # A wider prior spreads mass over big effects the data rule out, so it
  # penalizes H1: the Bayes factor for the effect drops.
  expect_lt(v(wide, "bf_10"), v(med, "bf_10"))
})

test_that("paired analysis equals the one-sample analysis of differences", {
  skip_on_cran() # The extended validation grid runs in the full local suite.
  withr::local_seed(113)
  a <- rnorm(20, 10, 2)
  b <- rnorm(20, 9, 2)
  expect_equal(
    bayes_paired_t(a, b)$value,
    bayes_one_sample_t(a - b)$value
  )
})

test_that("the bayes_* t functions validate their arguments", {
  skip_on_cran() # The extended validation grid runs in the full local suite.
  withr::local_seed(113)
  expect_error(bayes_one_sample_t(c(1, NA, 2)), "non-missing")
  expect_error(bayes_one_sample_t(1), "at least 2")
  expect_error(bayes_one_sample_t(rnorm(10), prior_scale = -1), "positive")
  expect_error(
    bayes_one_sample_t(rnorm(10), credible_level = 1.1),
    "\\(0, 1\\)"
  )
  expect_error(bayes_paired_t(rnorm(10), rnorm(11)), "same length")
})

test_that(
  base::paste0(
    "the likelihood is the exact noncentral t density past a noncentrality ",
    "of 37.62"
  ),
  {
    skip_on_cran()
    # t = 40.3 on 49 df: the likelihood peaks at delta sqrt(50) near 40,
    # where R's
    # dt() with ncp rests on pt()'s normal approximation. The series density of
    # the noncentral t gives posterior mean 5.606841, median 5.59740, 95 percent
    # interval [4.47380, 6.79260], and BF10 5.353674e35. The quantiles are read
    # off a grid of step .0036.
    res <- expect_no_warning(bayes_one_sample_t(mean = 5.7, sd = 1, N = 50))
    expect_equal(v(res, "standardized_posterior_mean"), 5.606841,
      tolerance =
        1e-6
    )
    expect_equal(v(res, "bf_10"), 5.353674e35, tolerance = 1e-6)
    step <- diff(range(attr(res, "posterior")$delta))/8000
    expect_lt(abs(v(res, "standardized_posterior_median") - 5.59740), step)
    expect_lt(abs(v(res, "standardized_credible_lower") - 4.47380), step)
    expect_lt(abs(v(res, "standardized_credible_upper") - 6.79260), step)
    # Inside the range the likelihood is dt()'s, and the result is the
    # pinned ttestBF values above. On part of the grid dt() warns that full
    # precision may not have been achieved; the call gives no warning.
    expect_no_warning(bayes_one_sample_t(mean = 1, sd = 1, N = 30))
  }
)

test_that(
  base::paste0(
    "at a zero effect with a centered prior the posterior probability of a ",
    "positive effect is one half"
  ),
  {
    # A cumulative sum of whole grid cells up to and including the one at 0
    # gives less than one half, and more so at large N, where a fixed step is
    # wider than the posterior's spread.
    for (n in c(10L, 100L, 1000L, 1000000L)) {
      z <- bayes_one_sample_t(mean = 0, sd = 1, N = n)
      expect_equal(v(z, "posterior_probability_effect_positive"), 0.5,
        tolerance = 1e-9
      )
      expect_equal(v(z, "standardized_posterior_median"), 0, tolerance = 1e-9)
      expect_equal(v(z, "standardized_credible_lower"), -v(
        z,
        "standardized_credible_upper"
      ), tolerance = 1e-9)
      zn <- bayes_one_sample_t(
        mean = 0, sd = 1, N = n, prior_mean = 0,
        prior_sd = 0.5
      )
      expect_equal(v(zn, "posterior_probability_effect_positive"), 0.5,
        tolerance = 1e-9
      )
    }
    z <- bayes_paired_t(mean_diff = 0, sd_diff = 2, N = 40)
    expect_equal(v(z, "posterior_probability_effect_positive"), 0.5,
      tolerance = 1e-9
    )
    z <- bayes_independent_t(
      mean_1 = 3, sd_1 = 1, n_1 = 30,
      mean_2 = 3, sd_2 = 1.2, n_2 = 25
    )
    expect_equal(v(z, "posterior_probability_effect_positive"), 0.5,
      tolerance = 1e-9
    )
  }
)

test_that("reversing the sign of the effect reflects the posterior", {
  for (n in c(12L, 400L, 100000L)) {
    m <- 1.3/sqrt(n)
    up <- bayes_one_sample_t(mean = m, sd = 1, N = n)
    dn <- bayes_one_sample_t(mean = -m, sd = 1, N = n)
    expect_equal(
      v(up, "posterior_probability_effect_positive") + v(
        dn,
        "posterior_probability_effect_positive"
      ), 1,
      tolerance = 1e-8
    )
    expect_equal(v(up, "standardized_posterior_median"),
      -v(dn, "standardized_posterior_median"),
      tolerance = 1e-8
    )
    expect_equal(v(up, "standardized_credible_lower"), -v(
      dn,
      "standardized_credible_upper"
    ),
    tolerance = 1e-8
    )
  }
  up <- bayes_independent_t(
    mean_1 = 3.4, sd_1 = 1, n_1 = 30,
    mean_2 = 3, sd_2 = 1, n_2 = 30
  )
  dn <- bayes_independent_t(
    mean_1 = 3, sd_1 = 1, n_1 = 30,
    mean_2 = 3.4, sd_2 = 1, n_2 = 30
  )
  expect_equal(
    v(up, "posterior_probability_effect_positive") + v(
      dn,
      "posterior_probability_effect_positive"
    ), 1,
    tolerance = 1e-8
  )
})

test_that("the posterior summaries agree with adaptive quadrature", {
  # The credible interval holds credible_level of the posterior mass, and
  # P(delta > 0) and the median agree with integrate() of the unnormalized
  # posterior, from small samples to large ones.
  prior <- .bayes_t_prior()
  check <- function(t, n, conf = 0.95) {
    df <- n - 1
    f <- function(d) .nc_t_density(t, df, d*sqrt(n))*prior[["dens"]](d)
    post <- .bayes_t_posterior(t, df, n, prior, conf)
    a <- post[["grid"]][1L]
    b <- post[["grid"]][length(post[["grid"]])]
    I <- function(l, u) {
      integrate(f, l, u,
        rel.tol = 1e-11,
        subdivisions = 2000L
      )[["value"]]
    }
    m <- I(a, b)
    expect_lt(abs(I(post[["lower"]], post[["upper"]])/m - conf), 2e-6)
    expect_lt(abs(post[["p_pos"]] - I(max(0, a), b)/m), 2e-6)
    expect_lt(abs(I(a, post[["median"]])/m - 0.5), 2e-6)
  }
  check(0.5, 3L)
  check(-4, 5L)
  check(2, 200L)
  check(1, 100000L, conf = 0.90)
})

test_that(
  "the directional probability conditions on the continuous effect model",
  {
    fit <- bayes_one_sample_t(
      mean = 0.4, sd = 1, N = 25,
      credible_level = 0.90
    )
    value <- fit[["value"]][fit[[
      "term"
    ]] == "posterior_probability_effect_positive"]
    # T = (Z + sqrt(N)*delta)/sqrt(V/df), with V independently chi-squared.
    # Integrating over V gives the likelihood without a noncentral-t routine.
    joint <- function(delta) {
      vapply(delta, function(d) {
        conditional <- function(v) {
          scale <- sqrt(v/24)
          scale*stats::dnorm(2*scale - 5*d)*stats::dchisq(v, df = 24)
        }
        like <- stats::integrate(conditional, 0, 160, abs.tol = 1e-13)[[
          "value"
        ]]
        like*stats::dcauchy(d, scale = sqrt(2)/2)
      }, numeric(1L))
    }
    positive <- stats::integrate(joint, 0, 5, rel.tol = 1e-9)$value
    negative <- stats::integrate(joint, -5, 0, rel.tol = 1e-9)$value
    expect_length(value, 1L)
    expect_lt(abs(value - positive/(positive + negative)), 1e-6)
    expect_identical(names(attr(fit, "posterior")), c("delta", "density"))
    expect_true(all(fit[["credible_level"]] == 0.90))
    expect_match(paste(capture.output(print(fit)), collapse = " "),
      "Posterior credible level: 90%",
      fixed = TRUE
    )
  }
)
