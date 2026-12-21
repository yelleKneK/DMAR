test_that("ci_R2() returns a data frame with ci_lower and ci_upper", {
  result <- ci_R2(R2 = 0.25, N = 100, p = 5, conf_level = 0.95)
  expect_s3_class(result, "data.frame")
  expect_true("ci_lower" %in% result$term)
  expect_true("ci_upper" %in% result$term)
})

test_that("ci_R2() ci_lower < R2 < ci_upper for random predictors", {
  R2 <- 0.25
  result <- ci_R2(
    R2 = R2, N = 100, p = 5, conf_level = 0.95,
    random_predictors = TRUE
  )
  ll <- result[result$term == "ci_lower", "value"]
  ul <- result[result$term == "ci_upper", "value"]
  expect_lt(ll, R2)
  expect_gt(ul, R2)
})

test_that("ci_R2() ci_lower < R2 < ci_upper for fixed predictors", {
  R2 <- 0.25
  result <- ci_R2(
    R2 = R2, N = 100, p = 5, conf_level = 0.95,
    random_predictors = FALSE
  )
  ll <- result[result$term == "ci_lower", "value"]
  ul <- result[result$term == "ci_upper", "value"]
  expect_lt(ll, R2)
  expect_gt(ul, R2)
})

test_that("ci_R2() gives same result from F_value as from R2", {
  r_from_r2 <- ci_R2(R2 = 0.25, N = 100, p = 5, conf_level = 0.95)
  r_from_f <- ci_R2(F_value = 6.266667, N = 100, p = 5, conf_level = 0.95)
  expect_equal(r_from_r2$value, r_from_f$value, tolerance = 1e-4)
})

test_that("ci_R2() wider CI with lower confidence level", {
  r95 <- ci_R2(R2 = 0.20, N = 80, p = 3, conf_level = 0.95)
  r80 <- ci_R2(R2 = 0.20, N = 80, p = 3, conf_level = 0.80)
  width95 <- r95[r95$term == "ci_upper", "value"] - r95[
    r95$term == "ci_lower",
    "value"
  ]
  width80 <- r80[r80$term == "ci_upper", "value"] - r80[
    r80$term == "ci_lower",
    "value"
  ]
  expect_gt(width95, width80)
})

test_that("ci_R2() rejects a conf_level outside (0, 1)", {
  skip_on_cran() # The extended validation grid runs in the full local suite.
  # A percentage-scale conf_level (95 instead of .95) must not slip through and
  # return a [0, 1] interval.
  expect_error(ci_R2(R2 = 0.25, N = 100, p = 5, conf_level = 95),
    "'conf_level' must be a single number in (0, 1)",
    fixed = TRUE
  )
  expect_error(ci_R2(R2 = 0.25, N = 100, p = 5, conf_level = 0),
    "'conf_level' must be a single number in (0, 1)",
    fixed = TRUE
  )
  expect_error(ci_R2(R2 = 0.25, N = 100, p = 5, conf_level = 1),
    "'conf_level' must be a single number in (0, 1)",
    fixed = TRUE
  )
  expect_error(ci_R2(R2 = 0.25, N = 100, p = 5, conf_level = "0.95"),
    "'conf_level' must be a single number in (0, 1)",
    fixed = TRUE
  )
})

test_that("ci_R2() reproduces the Kelley (2008) worked example, p. 549", {
  # Kelley (2008, Multivariate Behavioral Research, 43, 524-555, p. 549)
  # forms the interval for the Bunce and West (1995) study (R2 = .39, N = 77,
  # eight random regressors) as ci.R2(R2 = .39, N = 77, K = 8,
  # conf.level = .95), "which yields .140 and .503 for the lower and upper
  # 95% confidence limits"; the prose also reports the width as .363. The
  # limits are printed to three decimals, so the anchors are exact at that
  # precision.
  result <- ci_R2(
    R2 = 0.39, N = 77, p = 8, conf_level = 0.95,
    random_predictors = TRUE
  )
  ll <- result$value[result$term == "ci_lower"]
  ul <- result$value[result$term == "ci_upper"]
  expect_equal(round(ll, 3), 0.140)
  expect_equal(round(ul, 3), 0.503)
  expect_equal(round(ul - ll, 3), 0.363)
})

test_that(
  "ci_R2() reproduces the Kelley (2008) Figure 1 crossing values, p. 533",
  {
    # Kelley (2008, p. 533) reads two equal-width pairs off Figure 1 (N = 100,
    # K = 5, 95% CIs; width defined by Equation 2, p. 528): the interval at
    # R2 = .1676 is as wide as the interval at R2 = .60, and the interval at
    # R2 = .5527 is as wide as the interval at R2 = .20. The crossing values
    # are printed to four decimals, so each crossing of the widths is within
    # half a unit of the fourth decimal of the value printed (they are
    # .1675525 and .5526655).
    width <- function(R2) {
      x <- ci_R2(
        R2 = R2, N = 100, p = 5, conf_level = 0.95,
        random_predictors = TRUE
      )
      x[["value"]][x[["term"]] == "ci_upper"] - x[["value"]][x[[
        "term"
      ]] == "ci_lower"]
    }
    crossing <- function(R2_other, interval) {
      width_other <- width(R2_other)
      stats::uniroot(function(R2) width(R2) - width_other, interval,
        tol = 1e-10
      )[["root"]]
    }
    expect_lte(abs(crossing(0.60, c(0.10, 0.30)) - 0.1676), 5e-5)
    expect_lte(abs(crossing(0.20, c(0.45, 0.65)) - 0.5527), 5e-5)
  }
)

test_that(
  base::paste0(
    "ci_R2() with fixed predictors reports the lower-limit clamp once, in ",
    "terms of the squared multiple correlation, and still returns the ",
    "interval"
  ),
  {
    msgs <- capture_warnings(
      result <- ci_R2(R2 = 0.02, N = 50, p = 5, random_predictors = FALSE)
    )
    expect_length(msgs, 1L)
    expect_match(
      msgs,
      base::paste0(
        "lower confidence limit on the population squared multiple ",
        "correlation coefficient is 0"
      )
    )
    expect_false(grepl("prob_greater", msgs))
    expect_equal(result$value[result$term == "ci_lower"], 0)
    expect_gt(result$value[result$term == "ci_upper"], 0)
  }
)

test_that(
  base::paste0(
    "ci_R2() with random predictors reports an upper limit that does not ",
    "exist as NA, with a warning"
  ),
  {
    # R2 = .003 with N = 50 and p = 3 is below the .025 quantile of the
    # distribution of R2 at rho^2 = 0, Beta(3 / 2, 46 / 2): no population
    # value leaves an area of .025 at or below it.
    q <- qbeta(0.025, 3/2, (50 - 3 - 1)/2)
    expect_equal(q, 0.004630471, tolerance = 1e-6)
    expect_warning(r <- ci_R2(R2 = 0.003, N = 50, p = 3),
      "the upper limit is undefined and reported as NA",
      class = "dmar_result_qualified"
    )
    up <- r$term == "ci_upper"
    expect_true(is.na(r$value[up]))
    expect_true(is.na(r$prob_less[up]))
    expect_true(is.na(r$prob_greater[up]))
    expect_identical(r$value[r$term == "ci_lower"], 0)
    # The same as with fixed predictors, where ci_nc_F() reports it.
    f <- suppressWarnings(ci_R2(
      R2 = 0.003, N = 50, p = 3,
      random_predictors = FALSE
    ))
    expect_true(is.na(f$value[f$term == "ci_upper"]))
    # A one-sided upper bound and ci_R() report it the same way.
    expect_warning(
      o <- ci_R2(
        R2 = 0.003, N = 50, p = 3, conf_level = NULL,
        alpha_lower = 0, alpha_upper = 0.05
      ),
      class = "dmar_result_qualified"
    )
    expect_true(is.na(o$value[o$term == "ci_upper"]))
    expect_warning(rr <- ci_R(R = sqrt(0.003), N = 50, p = 3),
      class = "dmar_result_qualified"
    )
    expect_true(is.na(rr$value[rr$term == "ci_upper"]))
    # Just above the quantile the upper limit exists, with no warning.
    expect_no_warning(a <- ci_R2(R2 = q + 1e-4, N = 50, p = 3))
    expect_gt(a$value[a$term == "ci_upper"], 0)
    expect_equal(a$prob_greater[a$term == "ci_upper"], 0.025)
    # Inside ss_aipe_R2() the procedure takes that interval as running from 0
    # to 0, without the warning.
    expect_no_warning(pl <- DMAR:::.ci_R2_planning(R2 = 0.003, N = 50, p = 3))
    expect_identical(pl$value[pl$term == "ci_upper"], 0)
    expect_equal(pl$prob_greater[pl$term == "ci_upper"], 0.025)
  }
)

test_that("ci_R2() finds a random-predictor lower limit between 0 and 1e-6", {
  # At N = 99, p = 3, the expected sample R2 for a population value of .10,
  # and 99 percent confidence, the distribution function of the sample R2
  # is above .995 at a population value of 0 (it is .9950007 there) and
  # below it at 1e-6, so the lower limit is in (0, 1e-6]. The reference
  # values are from uniroot() on the log scale at a tolerance of 1e-14,
  # applied to the negative binomial mixture of beta distributions summed
  # term by term with dnbinom() and pbeta(). The lower limit is where the
  # tail probability exceeds its value at 0 by 7e-7, which bounds its
  # accuracy in double precision to about 1e-9 of its value.
  R2 <- expected_R2(0.10, 99, 3)$value
  expect_no_warning(ci <- ci_R2(R2, N = 99, p = 3, conf_level = 0.99))
  lower <- ci$value[ci$term == "ci_lower"]
  upper <- ci$value[ci$term == "ci_upper"]
  expect_lt(lower, upper)
  expect_gt(lower, 0)
  expect_equal(lower, 8.066374975191e-07, tolerance = 1e-8)
  expect_equal(upper, 0.2950799881338, tolerance = 1e-10)
  expect_equal(.random_R2_cdf(R2, lower, 99, 3, lower_tail = FALSE), 0.005,
    tolerance = 1e-10
  )
  expect_equal(.random_R2_cdf(R2, upper, 99, 3), 0.005, tolerance = 1e-10)
  # The helper of the sample size planners gives the same limits.
  expect_identical(
    .ci_R2_random_limits_fast(R2, 99, 3, 0.005, 0.005),
    c(lower, upper)
  )
  # At the neighboring sample sizes the lower limit is 0 (N = 98) and
  # above 1e-6 (N = 100), and the limits are in order.
  for (N in c(98, 100)) {
    R2_N <- expected_R2(0.10, N, 3)$value
    ci_N <- ci_R2(R2_N, N = N, p = 3, conf_level = 0.99)
    expect_lt(ci_N$value[1L], ci_N$value[3L])
  }
  expect_identical(
    ci_R2(expected_R2(0.10, 98, 3)$value,
      N = 98, p = 3,
      conf_level = 0.99
    )$value[1L], 0
  )
})

test_that(
  ".random_R2_limit() finds the population value whose tail is the target",
  {
    # A lower limit in (0, 1e-6], an upper limit, a lower limit above .99,
    # and limits with 30 predictors and 1,000 cases, each to the accuracy
    # of the tail probability.
    R2 <- expected_R2(0.10, 99, 3)$value
    r <- .random_R2_limit(R2, 0.005, 99, 3, lower_tail = FALSE)
    expect_gt(r, 0)
    expect_lte(r, 1e-6)
    expect_equal(.random_R2_cdf(R2, r, 99, 3, lower_tail = FALSE), 0.005,
      tolerance = 1e-10
    )
    r <- .random_R2_limit(0.25, 0.025, 100, 5, lower_tail = TRUE)
    expect_equal(.random_R2_cdf(0.25, r, 100, 5), 0.025, tolerance = 1e-12)
    r <- .random_R2_limit(0.995, 0.05, 40, 2, lower_tail = FALSE)
    expect_gt(r, 0.99)
    expect_equal(.random_R2_cdf(0.995, r, 40, 2, lower_tail = FALSE), 0.05,
      tolerance = 1e-12
    )
    for (lower_tail in c(TRUE, FALSE)) {
      r <- .random_R2_limit(0.40, 0.01, 1000, 30, lower_tail = lower_tail)
      expect_equal(
        .random_R2_cdf(0.40, r, 1000, 30, lower_tail = lower_tail), 0.01,
        tolerance = 1e-12
      )
    }
  }
)

test_that(
  base::paste0(
    "the distribution of the sample R2 with random predictors is the ",
    "average over the predictors of the noncentral F"
  ),
  {
    # Given the predictors, the F statistic is noncentral F with
    # noncentrality theta V, where V is chi-square on N - 1 df and theta =
    # rho^2 / (1 - rho^2). Its average over V, by integrate(), is a form of
    # the distribution function that shares no code with the negative
    # binomial mixture of beta distributions; pf() with a noncentrality is
    # accurate to about 1e-9 in probability, so the two agree to 2e-9.
    conditional <- function(r, rho2, N, p, lower_tail) {
      df_2 <- N - p - 1
      F_r <- (r/p)/((1 - r)/df_2)
      stats::integrate(function(v) {
        stats::pf(F_r, p, df_2,
          ncp = rho2/(1 - rho2)*v,
          lower.tail = lower_tail
        )*stats::dchisq(v, N - 1)
      }, stats::qchisq(1e-16, N - 1),
      stats::qchisq(1e-16, N - 1, lower.tail = FALSE),
      rel.tol = 1e-10, subdivisions = 1000L
      )[["value"]]
    }
    cells <- data.frame(
      r = c(0.05, 0.30, 0.60, 0.25, 0.90, 0.40),
      rho2 = c(0.02, 0.10, 0.50, 0.30, 0.80, 0.35),
      N = c(10, 50, 30, 200, 25, 1000),
      p = c(1, 3, 8, 5, 2, 30)
    )
    for (i in seq_len(nrow(cells))) {
      s <- cells[i, ]
      for (lower_tail in c(TRUE, FALSE)) {
        series <- .random_R2_cdf(s$r, s$rho2, s$N, s$p, lower_tail)
        integral <- conditional(s$r, s$rho2, s$N, s$p, lower_tail)
        expect_lte(abs(series - integral), 2e-9)
      }
    }
  }
)

test_that(
  "the series and the inversion of the characteristic function agree",
  {
    # Beyond .random_R2_terms_max terms the probability comes from the
    # characteristic function (Gurland, 1968, Theorem 1). Over designs that
    # the series also covers, the two agree to 1e-11 in each tail.
    cells <- expand.grid(
      r = c(0.10, 0.50, 0.85), rho2 = c(0.05, 0.40, 0.90),
      design = 1:3
    )
    N <- c(30, 300, 3000)
    p <- c(2, 10, 40)
    for (i in seq_len(nrow(cells))) {
      s <- cells[i, ]
      n_i <- N[s$design]
      p_i <- p[s$design]
      window <- .random_R2_window(s$rho2, (n_i - 1)/2)
      for (lower_tail in c(TRUE, FALSE)) {
        series <- .random_R2_series(s$r, s$rho2, n_i, p_i,
          lower_tail = lower_tail, window = window, derivative = FALSE
        )
        inversion <- .random_R2_inversion(s$r, s$rho2, n_i, p_i,
          lower_tail = lower_tail
        )
        expect_lte(abs(series[1L] - inversion), 1e-11)
      }
    }
  }
)

test_that("ci_R2() refuses a design or an R2 with no interval", {
  # N at most p + 1 leaves no residual degrees of freedom.
  expect_error(ci_R2(R2 = 0.3, N = 6, p = 5), class = "dmar_argument_invalid")
  expect_error(ci_R2(R2 = 0.3, df_1 = 5, df_2 = 0),
    class = "dmar_argument_invalid"
  )
  # A model needs at least one predictor.
  expect_error(ci_R2(R2 = 0.3, N = 50, p = 0), class = "dmar_argument_invalid")
  # A sample R2 lies in [0, 1); an F statistic is at least 0.
  for (rf in c(TRUE, FALSE)) {
    expect_error(ci_R2(R2 = 1.2, N = 50, p = 5, random_predictors = rf),
      class = "dmar_argument_invalid"
    )
    expect_error(ci_R2(R2 = 1, N = 50, p = 5, random_predictors = rf),
      class = "dmar_argument_invalid"
    )
    expect_error(ci_R2(R2 = -0.1, N = 50, p = 5, random_predictors = rf),
      class = "dmar_argument_invalid"
    )
  }
  expect_error(ci_R2(F_value = -1, df_1 = 5, df_2 = 44),
    class = "dmar_argument_invalid"
  )
  expect_error(ci_R2(R2 = 0.3), class = "dmar_argument_invalid")
  # The smallest design with residual degrees of freedom is accepted (its
  # lower limit is 0, which a classed warning says).
  expect_warning(
    expect_s3_class(
      ci_R2(R2 = 0.95, N = 7, p = 5, random_predictors = FALSE),
      "dmar_tbl"
    ),
    class = "dmar_nc_F_clamp"
  )
})

test_that(
  "random-predictor R2 intervals resolve the upper population boundary",
  {
    es <- ci_R2(0.999999, N = 50, p = 5)
    # Independent normal/gamma quadrature of the exact Gaussian regression law.
    expect_lt(abs(es$value[1] - 0.999997996144497), 1e-9)
    expect_lt(abs(es$value[3] - 0.999999375365784), 1e-9)
    expect_lt(es$value[1], es$value[2])
    expect_gt(es$value[3], es$value[2])
    es <- ci_R2(0.12, N = 50, p = 5)
    tail <- stats::pf((0.12/0.88)*44/5, 5, 44, lower.tail = FALSE)
    expect_equal(es$prob_less[1], tail)
    expect_true(is.list(attr(es, "endpoint_diagnostics")))
  }
)
