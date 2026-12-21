test_that("three just-identified blocks put all joint misfit between blocks", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939
  f <- list(v = paste0("x", 1:3), t = paste0("x", 4:6), s = paste0("x", 7:9))
  expect_no_warning(x <- sem_between_construct_test(d, f))
  expect_equal(x$statistic, 85.30552, tolerance = 1e-6)
  expect_equal(x$df, 24)
  expect_equal(x$p_value, stats::pchisq(x$statistic, 24, lower.tail = FALSE))
  expect_equal(unname(attr(x, "fit_statistics")["df", "reference"]), 0)
  expect_lt(attr(x, "reference_theta_min_eigenvalue"), 0)
  f <- f[c("s", "v")]
  d$x5 <- NA_real_
  y <- sem_between_construct_test(d, f)
  expect_equal(y$N, 301L)
  expect_equal(y$df, 8L)
  d$x1[c(5, 21)] <- NA_real_
  z <- sem_between_construct_test(d, f)
  expect_identical(attr(z, "rows_used"), setdiff(seq_len(301), c(5, 21)))
})

test_that("nonzero within-construct df are retained in the comparison", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939
  f <- list(v = paste0("x", 1:4), t = paste0("x", 5:9))
  x <- sem_between_construct_test(d, f)
  info <- attr(x, "fit_statistics")
  expect_equal(unname(info["df", "reference"]), 7)
  expect_equal(x$df, 4*5 - 1)
  L <- lapply(attr(x, "fits"), lavaan::logLik)
  expect_equal(x$statistic, 2*(as.numeric(L$reference) - as.numeric(L$joint)),
               tolerance = 1e-6)
})
