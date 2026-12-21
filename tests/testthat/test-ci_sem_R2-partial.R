two_factor_fits <- function() {
  group <- rep(1:2, each = 3)
  S <- 0.6^2 * ifelse(outer(group, group, "=="), 1, 0.95)
  diag(S) <- 1
  dimnames(S) <- rep(list(paste0("x", 1:6)), 2)
  fit_with <- function(model, f = lavaan::sem) {
    f(model, sample.cov = S, sample.nobs = 160, sample.cov.rescale = FALSE)
  }
  list(
    fit = fit_with("a =~ x1+x2+x3; b =~ x4+x5+x6; b ~ a"),
    same_factor = fit_with("f =~ x1+x2+x3+x4+x5+x6", lavaan::cfa),
    null = fit_with("a =~ x1+x2+x3; b =~ x4+x5+x6; b ~ 0*a")
  )
}

test_that("a likelihood set containing R squared of one has upper limit one", {
  skip_if_not_installed("lavaan")
  fits <- two_factor_fits()
  # A latent correlation of one lies inside the likelihood-ratio cutoff.
  at_one <- 2 * as.numeric(
    lavaan::logLik(fits$fit) - lavaan::logLik(fits$same_factor)
  )
  expect_lt(at_one, stats::qchisq(0.95, 1))
  x <- ci_sem_R2(fits$fit, "b")
  expect_identical(x$interval_status, "reaches_one")
  expect_identical(x$ci_upper, 1)
  expect_gt(x$ci_lower, 0)
  expect_lt(x$ci_lower, x$estimate)
  expect_equal(x$estimate, 0.95^2, tolerance = 2e-5)
  # The profile at one holds the outcome disturbance at zero, which is the
  # one-factor model.
  spec <- DMAR:::.sem_R2_fit_spec(fits$fit, "b")
  profile <- DMAR:::.sem_R2_profile(
    fits$fit, spec$pt, spec$opts, spec$outcome, spec$slopes
  )
  expect_equal(profile(1), at_one, tolerance = 1e-5)
})

test_that("an unverified endpoint preserves the estimate and the tested null", {
  skip_if_not_installed("lavaan")
  fits <- two_factor_fits()
  local_mocked_bindings(.sem_R2_fit_interval = function(...) {
    DMAR:::.dmar_refuse("No verified endpoint.", "computation_failed")
  })
  e <- tryCatch(ci_sem_R2(fits$fit, "b"), dmar_computation_failed = identity)
  expect_s3_class(e, "dmar_computation_failed")
  x <- e$partial_result
  expect_identical(x$interval_status, "endpoint_unverified")
  expect_equal(x$estimate, 0.95^2, tolerance = 2e-5)
  expect_equal(x$df_zero, 1)
  expected_LR <- 2 * as.numeric(
    lavaan::logLik(fits$fit) - lavaan::logLik(fits$null)
  )
  expect_equal(x$LR_zero, expected_LR, tolerance = 1e-5)
  expect_equal(
    x$p_value,
    stats::pchisq(expected_LR, 1, lower.tail = FALSE),
    tolerance = 1e-7
  )
  expect_true(is.na(x$ci_lower) && is.na(x$ci_upper))
  expect_equal(attr(x, "conf_level"), 0.95)
  bad <- tryCatch(ci_sem_R2(fits$fit, "x1"), dmar_argument_invalid = identity)
  expect_null(bad$partial_result)
})
