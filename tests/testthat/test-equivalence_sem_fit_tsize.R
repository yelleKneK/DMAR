test_that("Yuan et al. example and published regressions are reproduced", {
  out <- equivalence_sem_fit_tsize(28.098, 23, 145, 502.279, 9,
                                   reference_values = TRUE)
  expect_identical(round(out$bound, 3), c(0.083, 0.931))
  ref <- attr(out, "reference_values")
  expect_equal(ref$adjusted, c(0.06877395, 0.09066032, 0.11636622, 0.13487302,
                               0.94115558, 0.87417498, 0.82833795, 0.79812460),
               tolerance = 1e-7)
  expect_equal(out$estimate, c(sqrt(5.098/(23*144)), 1 - 5.098/466.279))
  # Independently invert both tails at a different level.
  lo <- function(chisq, df, tail) {
    stats::uniroot(function(x) stats::pchisq(chisq, df, ncp = x) - tail,
                   c(0, 2000), tol = 1e-10)$root
  }
  other <- equivalence_sem_fit_tsize(55, 20, 500, 250, 8, alpha_level = 0.1)
  expect_equal(other$bound, c(sqrt(lo(55, 20, 0.1)/(499*20)),
                              1 - lo(55, 20, 0.05)/lo(250, 28, 0.95)),
               tolerance = 1e-7)
})

test_that("denominator boundaries and calibration scope are explicit", {
  out <- equivalence_sem_fit_tsize(0.02, 3, 24, 0.01, 4,
                                   reference_values = TRUE)
  expect_true(is.na(out$estimate[2]) && is.na(out$bound[2]))
  expect_equal(out$bound[1], 0)
  expect_true(all(is.na(attr(out, "reference_values")$adjusted)))
  expect_null(attr(equivalence_sem_fit_tsize(28, 10, 100, 100, 6),
                   "reference_values"))
  expect_error(equivalence_sem_fit_tsize(28, 10, 100, 100, 6, 0.1, TRUE),
               "regressions require")
  expect_error(equivalence_sem_fit_tsize(28, 30, 100, 100, 6), "moments")
  expect_error(equivalence_sem_fit_tsize(28, 3, 3, 100, 6), "full-rank")
})
