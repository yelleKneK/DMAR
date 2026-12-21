test_that("smd() returns a data frame with term and value columns", {
  result <- smd(mean_1 = 1, mean_2 = 0, s = 1)
  expect_s3_class(result, "data.frame")
  expect_named(result, c("term", "value", "result_id"))
  expect_equal(result$term, "smd")
})

test_that("smd() from summary data matches raw data calculation", {
  withr::local_seed(113)
  g1 <- rnorm(25, mean = 0.5, sd = 1)
  g2 <- rnorm(25, mean = 0, sd = 1)
  result_raw <- smd(group_1 = g1, group_2 = g2)
  result_summary <- smd(
    mean_1 = mean(g1), mean_2 = mean(g2),
    s_1 = sd(g1), s_2 = sd(g2), n_1 = 25, n_2 = 25
  )
  expect_equal(result_raw$value, result_summary$value, tolerance = 1e-10)
})

test_that("smd() biased estimate is correct for known inputs", {
  # The standardized difference is (1 - 0) / 1 = 1
  result <- smd(mean_1 = 1, mean_2 = 0, s = 1)
  expect_equal(result$value, 1)
})

test_that(
  base::paste0(
    "smd() unbiased estimate is smaller in magnitude than biased for small ",
    "samples"
  ),
  {
    result_biased <- smd(
      mean_1 = 1, mean_2 = 0, s_1 = 1, s_2 = 1, n_1 = 10,
      n_2 = 10
    )
    result_unbiased <- smd(
      mean_1 = 1, mean_2 = 0, s_1 = 1, s_2 = 1, n_1 = 10,
      n_2 = 10, unbiased = TRUE
    )
    expect_lt(abs(result_unbiased$value), abs(result_biased$value))
  }
)

test_that("smd() errors when both raw data and summary values are provided", {
  expect_error(
    smd(group_1 = c(1, 2, 3), group_2 = c(0, 1, 2), mean_1 = 2),
    "raw data"
  )
})

test_that("smd() errors when n is needed for unbiased but not given", {
  expect_error(
    smd(mean_1 = 1, mean_2 = 0, s = 1, unbiased = TRUE),
    "sample sizes"
  )
})

test_that(
  base::paste0(
    "smd() unbiased correction does not overflow at large samples (gamma ",
    "-> lgamma)"
  ),
  {
    # gamma() overflows above df/2 ~ 171.6; the log-scale factor must stay
    # finite.
    J <- function(df) exp(lgamma(df/2) - lgamma((df - 1)/2))/sqrt(df/2)
    for (n in c(173, 200, 500)) {
      v <- smd(
        mean_1 = 1, mean_2 = 0, s_1 = 1, s_2 = 1, n_1 = n, n_2 = n,
        unbiased = TRUE
      )$value
      expect_true(is.finite(v))
      expect_equal(v, J(2*n - 2), tolerance = 1e-12)
    }
    # Small df is unchanged relative to the exact factor.
    expect_equal(
      smd(
        mean_1 = 1, mean_2 = 0, s_1 = 1, s_2 = 1, n_1 = 10, n_2 = 10,
        unbiased = TRUE
      )$value,
      J(18),
      tolerance = 1e-12
    )
  }
)

test_that("smd() errors on unresolvable input rather than returning NULL", {
  expect_error(smd(mean_1 = 1, s = 2), class = "dmar_argument_invalid")
  expect_error(smd(group_1 = c(1, 2, 3)), class = "dmar_argument_invalid")
  expect_error(smd(mean_1 = 1, mean_2 = 0), class = "dmar_argument_invalid")
})

test_that("smd() refuses the Hedges correction on 1 degree of freedom", {
  # Reachable only from summary statistics with n_1 + n_2 = 3. J(1) = 0
  # regardless of the means and standard deviation.
  err <- expect_error(
    smd(mean_1 = 1, mean_2 = 0, s = 1, n_1 = 2, n_2 = 1, unbiased = TRUE),
    class = "dmar_hedges_correction_undefined"
  )
  expect_identical(err$df, 1)
  expect_match(conditionMessage(err), "smd(unbiased = TRUE)", fixed = TRUE)
  expect_equal(smd(mean_1 = 1, mean_2 = 0, s = 1, n_1 = 2, n_2 = 1)$value, 1)
  expect_equal(
    smd(mean_1 = 1, mean_2 = 0, s = 1, n_1 = 2, n_2 = 2, unbiased = TRUE)$value,
    gamma(1)/gamma(1/2),
    tolerance = 1e-12
  )
})

test_that("smd() returns the pooled standard deviation as an attribute", {
  withr::local_seed(113)
  g1 <- rnorm(12, 10, 2)
  g2 <- rnorm(15, 9, 3)
  pooled <- sqrt((11*var(g1) + 14*var(g2))/25)
  raw <- smd(group_1 = g1, group_2 = g2)
  expect_equal(attr(raw, "pooled_sd"), pooled)
  expect_equal(raw$value, (mean(g1) - mean(g2))/pooled)
  from_sds <- smd(
    mean_1 = mean(g1), mean_2 = mean(g2), s_1 = sd(g1),
    s_2 = sd(g2), n_1 = 12, n_2 = 15
  )
  expect_equal(attr(from_sds, "pooled_sd"), pooled)
  from_s <- smd(mean_1 = 10, mean_2 = 9, s = 2.5)
  expect_identical(attr(from_s, "pooled_sd"), 2.5)
  # The unbiased estimate is standardized by the same pooled SD.
  expect_equal(attr(
    smd(group_1 = g1, group_2 = g2, unbiased = TRUE),
    "pooled_sd"
  ), pooled)
  expect_identical(nrow(raw), 1L)
})
