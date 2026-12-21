test_that("symmetric trimming agrees with the independent Yuen calculation", {
  x <- c(2, 6, 1, 7, 14, 3, 18, 7, 6, 8, 3, 55, 55)
  y <- c(1, 2, 4, 7, 8, 9, 9, 14, 20, 21, 60)
  result <- yuen_t(x, y)
  ref <- c(-15/7, 12.04398365096273, -10.95329688331324, 6.66758259759896)
  terms <- c("trimmed_mean_difference", "df", "ci_lower", "ci_upper")
  expect_equal(result$value[match(terms, result$term)], ref, tolerance = 1e-12)
  interval <- ci_trimmed_mean(x, y)
  expect_equal(interval$value[match(terms, interval$term)], ref,
    tolerance = 1e-12
  )
  expect_equal(
    result$value[result$term == "t_value"],
    (ref[1]/result$value[result$term == "se"])
  )
})

test_that("asymmetric trimming reports both tails, totals and actual counts", {
  x <- c(NA, 0, 2, 3, 6, 7, 10, 11, 16, 80)
  r <- ci_trimmed_mean(x, trim = c(upper = 0.30, lower = 0.20))
  # Of nine finite values, remove 0 and the two largest scores. The
  # retained six are 2, 3, 6, 7, 10, 11; Winsorize at 2 and 11.
  win <- c(2, 2, 3, 6, 7, 10, 11, 11, 11)
  expected_se <- sqrt(sum((win - mean(win))^2)/(6*5))
  pick <- function(name) r$value[match(name, r$term)]
  expect_equal(pick(c("trimmed_mean", "se", "df")), c(6.5, expected_se, 5))
  expect_equal(
    pick(c("ci_lower", "ci_upper")),
    6.5 + stats::qt(c(0.025, 0.975), 5)*expected_se
  )
  expect_equal(
    pick(c(
      "percent_trim_requested_lower",
      "percent_trim_requested_upper", "percent_trim_requested_total"
    )),
    c(20, 30, 50)
  )
  expect_equal(pick(c(
    "n_x", "n_retained_x", "n_trimmed_lower_x",
    "n_trimmed_upper_x", "n_trimmed_total_x"
  )), c(9, 6, 1, 2, 3))
  expect_equal(pick(c(
    "percent_trimmed_lower_x", "percent_trimmed_upper_x",
    "percent_trimmed_total_x"
  )), 100*c(1, 2, 3)/9)
  reversed <- ci_trimmed_mean(-x, trim = c(0.30, 0.20))
  expect_equal(
    reversed$value[match(c("ci_lower", "ci_upper"), reversed$term)],
    -rev(pick(c("ci_lower", "ci_upper")))
  )
})

test_that("zero trimming agrees with Student and Welch across alternatives", {
  x <- c(-2, 0, 1, 4, 5, 6, NA_real_)
  y <- c(2, 3, 5, 9, 10)
  reference <- stats::t.test(x, conf.level = 0.90)
  r <- ci_trimmed_mean(x, trim = 0, conf_level = 0.90)
  expect_equal(
    r$value[match(c("ci_lower", "ci_upper"), r$term)],
    as.numeric(reference$conf.int)
  )
  for (direction in c("two.sided", "greater", "less")) {
    reference <- stats::t.test(x, y, mu = 3, alternative = direction)
    r <- yuen_t(x, y, trim = 0, null_mean_diff = 3, alternative = direction)
    expect_equal(r$value[match(c(
      "t_value", "df", "p_value", "ci_lower",
      "ci_upper"
    ), r$term)], unname(c(
      reference$statistic, reference$parameter,
      reference$p.value, reference$conf.int
    )))
  }
  base <- yuen_t(x, y)
  for (scale in c(1e-150, 1e150)) {
    scaled <- yuen_t(x*scale, y*scale)
    terms <- c("df", "t_value", "p_value")
    expect_equal(
      scaled$value[match(terms, scaled$term)],
      base$value[match(terms, base$term)]
    )
    terms <- c("ci_lower", "ci_upper")
    expect_equal(
      scaled$value[match(terms, scaled$term)]/scale,
      base$value[match(terms, base$term)]
    )
  }
})

test_that("trimming validates tails, usable samples and sampling uncertainty", {
  for (trim in list(c(0.6, 0.4), -0.1, Inf, NA_real_, c(a = 0.1, b = 0.3))) {
    expect_error(
      ci_trimmed_mean(1:10, trim = trim), class = "dmar_argument_invalid"
    )
  }
  expect_error(ci_trimmed_mean(1, trim = 0), class = "dmar_argument_invalid")
  expect_error(ci_trimmed_mean(c(1, Inf, 2)), class = "dmar_argument_invalid")
  expect_error(yuen_t(1:5), class = "dmar_argument_invalid")
  expect_error(ci_trimmed_mean(rep(1, 10)), class = "dmar_argument_invalid")
  one_constant <- ci_trimmed_mean(rep(0, 6), 1:8, trim = 0)
  expect_equal(one_constant$value[one_constant$term == "df"], 7)
})
