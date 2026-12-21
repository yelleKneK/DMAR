test_that("structural fit is invariant to structural variable ordering", {
  skip_if_not_installed("lavaan")
  model <- "a =~ x1+x2+x3; b =~ x4+x5+x6; c =~ x7+x8+x9"
  d <- lavaan::HolzingerSwineford1939
  f <- lavaan::cfa(model, d, likelihood = "wishart")
  expect_false("ci_lower" %in% names(sem_fit_structural(f, "b~a;c~b;a~~a")))
  for (kind in c("normal", "sandwich")) {
    expect_warning(a <- sem_fit_structural(f, "b~a;c~b;a~~a", kind,
                                           intervals = TRUE), "coverage")
    b <- suppressWarnings(sem_fit_structural(f, "a~~a;c~b;b~a", kind,
                                             intervals = TRUE))
    expect_equal(a$estimate, b$estimate, tolerance = 1e-5)
    expect_equal(a$ci_lower, b$ci_lower, tolerance = 1e-5)
    expect_equal(a$ci_upper, b$ci_upper, tolerance = 1e-5)
    expect_equal(attr(a, "structural_test")$df, 1)
  }
  expect_error(sem_fit_structural(f, "b~a; a~~a"), "all first-stage")
})

test_that("Lai's curvature estimator uses its own latent discrepancy target", {
  skip_if_not_installed("lavaan")
  m <- "a =~ x1+x2+x3; b =~ x4+x5+x6; c =~ x7+x8+x9"
  f <- lavaan::cfa(m, lavaan::HolzingerSwineford1939, likelihood = "wishart")
  x <- sem_fit_structural(f, "b~a;c~b;a~~a", method = "lai")
  expect_identical(x$term, c("rmsea", "cfi"))
  expect_true(all(is.finite(x$estimate)))
  expect_false("ci_lower" %in% names(x))
})

test_that("Lai points and intervals match profiled moment derivatives", {
  skip_if_not_installed("lavaan")
  m <- "a =~ x1+x2+x3; b =~ x4+x5+x6; c =~ x7+x8+x9"
  d <- lavaan::HolzingerSwineford1939
  f <- lavaan::cfa(m, d, likelihood = "wishart")
  # Numerical derivatives of both stages, including the case scores, and
  # an analytic Gaussian chain fit. The sandwich upper CFI limit exceeds 1.
  oracle <- list(
    normal = c(0.397680398, 0.679635641, 0.174926973,
               0.475959960, 0.534509076, 0.883311321),
    sandwich = c(0.361321384, 0.735538075, 0, 0.458343188,
                 0.568829376, 1.012732961)
  )
  for (kind in names(oracle)) {
    out <- suppressWarnings(sem_fit_structural(
      f, "b~a;c~b;a~~a", kind, intervals = TRUE, method = "lai"
    ))
    expect_equal(c(out$estimate, out$ci_lower, out$ci_upper), oracle[[kind]],
                 tolerance = 2e-5)
  }
  d$x1[1L] <- NA_real_
  incomplete <- lavaan::cfa(m, d, likelihood = "wishart")
  expect_error(sem_fit_structural(incomplete, "b~a;c~b;a~~a", method = "lai"),
               class = "dmar_unsupported_model")
})
