test_that("Lai missing-data RMSEA agrees with the author's saturated fit", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939[paste0("x", 1:6)]
  model <- "a =~ x1+x2+x3; b =~ x4+x5+x6"
  withr::local_seed(23124)
  d[stats::runif(nrow(d)) < 0.3, 5:6] <- NA_real_
  fit <- lavaan::cfa(model, d, missing = "fiml")
  x <- sem_fit_missing(fit)
  expect_equal(x$rmsea, 0.09408983, tolerance = 1e-5)
  expect_equal(x$rmsea_ci_lower, 0.02288672, tolerance = 1e-5)
  expect_equal(x$rmsea_ci_upper, 0.1310801, tolerance = 1e-5)
  expect_equal(x$complete_cases, sum(stats::complete.cases(d)))
  expect_equal(x$N, nrow(d))
  expect_error(sem_fit_missing(lavaan::cfa(model, d)), "FIML")
})
