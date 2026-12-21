test_that("small-sample multipliers use N - 1 and the original baseline", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939
  m <- "a =~ x1+x2+x3; b =~ x4+x5+x6"
  f <- lavaan::cfa(m, d, likelihood = "wishart")
  x <- sem_fit_small_sample(f, "yuan")
  expect_equal(x$multiplier, 1 - (4 + 12 + 7)/(6*300))
  z <- sem_fit_small_sample(f, "swain")
  moments <- function(k) (k^2 + k)/2
  q <- stats::uniroot(function(k) moments(k) - (21 - z$df), c(1, 6),
                      tol = 1e-12)$root
  cubic <- function(k) k*(2*k^2 + 3*k - 1)
  expect_equal(z$multiplier, 1 - (cubic(6) - cubic(q))/(12*z$df*300))
  fm <- lavaan::fitMeasures(f, c("baseline.chisq", "baseline.df"))
  expect_equal(z$tli, 1 - (z$chisq_corrected/z$df - 1)/
                 (unname(fm[1L]/fm[2L]) - 1))
  expect_error(sem_fit_small_sample(f, "bartlett"), "unrestricted")
  one <- lavaan::cfa("a =~ x1+x2+x3+x4", d, likelihood = "wishart")
  expect_equal(sem_fit_small_sample(one, "bartlett")$multiplier,
               1 - (4 + 8 + 5)/(6*300))
  expect_error(sem_fit_small_sample(lavaan::cfa(m, d), "swain"), "Wishart")
})
