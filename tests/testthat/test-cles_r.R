test_that("cles_r reproduces the published conditional probabilities", {
  # Liu, Carlson, and Kelley (2019), Example 1 and Tables 1 and 2.
  expect_equal(round(cles_r(0.4)$cles, 2), 0.63)
  act <- pnorm((22 - 20.9)/4.8)
  asvab <- cles_r(0.767, act, seq(0.2, 0.8, by = 0.1))
  expect_equal(
    round(asvab$cles, 2),
    c(0.98, 0.95, 0.90, 0.83, 0.73, 0.59, 0.43)
  )
  p <- seq(0.2, 0.9, by = 0.1)
  expected <- cbind(
    c(0.81, 0.72, 0.64, 0.54, 0.45, 0.36, 0.26, 0.15),
    c(0.84, 0.77, 0.69, 0.62, 0.54, 0.45, 0.36, 0.25),
    c(0.86, 0.80, 0.73, 0.67, 0.60, 0.53, 0.44, 0.33)
  )
  for (j in seq_len(3)) {
    R <- c(0.14, 0.36, 0.51)[j]
    expect_equal(round(cles_r(R, p, p)$cles, 2), expected[, j])
  }
})

test_that("cles_r distinguishes the outcome tail and the conditioning event", {
  negative <- cles_r(-0.6, 0.7, 0.8)
  positive <- cles_r(0.6, 0.7, 0.8)
  expect_equal(negative$y_tail, "below")
  expect_equal(negative$y_cutoff_percentile, 0.2)
  expect_equal(positive$y_tail, "above")
  expect_equal(positive$y_cutoff_percentile, 0.8)
  expect_equal(negative$cles, positive$cles)
  expect_equal(negative$unconditional_probability, 0.2)
  # Integrate conditional Y below its physical, unreflected threshold
  # over the observed positive tail of X. Conditioning at a single X
  # would omit that integral.
  expected <- integrate(function(x) {
    dnorm(x)*pnorm((qnorm(0.2) + 0.6*x)/0.8)
  }, qnorm(0.7), Inf)$value/0.3
  expect_equal(negative$cles, expected, tolerance = 1e-8)
  r <- seq(-1, 1, length.out = 21)
  expect_equal(cles_r(r)$cles, 0.5 + asin(abs(r))/pi, tolerance = 1e-13)
})

test_that(
  "cles_r handles degenerate correlations and attainable conditioning events",
  {
    expect_equal(cles_r(0, 0.95, 0.6)$cles, 0.4)
    expect_equal(cles_r(-1, 0.6, 0.8)$cles, 0.5)
    expect_equal(cles_r(1, 0.8, 0.6)$cles, 1)
    expect_equal(cles_r(0.6, 0, c(0, 0.9, 1))$cles, c(1, 0.1, 0))
    expect_error(cles_r(0, 1), class = "dmar_argument_invalid")
    expect_error(cles_r(1.01), class = "dmar_argument_invalid")
    expect_error(cles_r(NA_real_), class = "dmar_argument_invalid")
    expect_error(cles_r(0.3, 0.2, -0.01), class = "dmar_argument_invalid")
    expect_error(cles_r(c(0.1, 0.2), c(0.4, 0.5, 0.6)),
      class = "dmar_argument_invalid"
    )
  }
)
