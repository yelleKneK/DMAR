test_that("Lai fit differences reproduce author code on reordered variables", {
  skip_if_not_installed("lavaan")
  withr::local_seed(52261)
  labels <- paste0("V", 1:12)
  cov_model <- function(weights, correlations) {
    k <- 12/length(weights)
    P <- diag(k)
    P[lower.tri(P)] <- correlations
    P <- P + t(P) - diag(k)
    L <- kronecker(diag(k), matrix(weights))
    C <- L %*% P %*% t(L)
    diag(C) <- 1
    C
  }
  A <- cov_model(c(0.6, 0.7, 0.8), c(0.3, 0.4, 0.5, 0.3, 0.4, 0.5))
  B <- cov_model(c(0.6, 0.7, 0.7, 0.8), c(0.4, 0.5, 0.5))
  S <- 0.4*A + 0.6*B
  d <- as.data.frame(matrix(rnorm(500*12), 500) %*% chol(S))
  names(d) <- labels
  a <- lavaan::cfa("f1 =~ V1+V2+V3; f2 =~ V4+V5+V6; f3 =~ V7+V8+V9;
                   f4 =~ V10+V11+V12", d)
  b <- lavaan::cfa("f3 =~ V9+V10+V11+V12; f2 =~ V5+V6+V7+V8;
                   f1 =~ V1+V2+V3+V4", d)
  # Matching Study 1 and the author's R function fit.diff().
  dis <- sem_fit_difference_ci(a, b, moment_covariance = "normal")
  expect_equal(dis$estimate, c(0.001013609, 0.002312980), tolerance = 1e-5)
  expect_equal(dis$se, c(0.01000362, 0.02201981), tolerance = 1e-5)
  emp <- sem_fit_difference_ci(a, b)
  expect_equal(emp$estimate, c(0.0008542541, 0.002688284), tolerance = 1e-5)
  expect_equal(emp$se, c(0.009828306, 0.02172682), tolerance = 1e-5)
  reversed <- sem_fit_difference_ci(b, a)
  expect_equal(reversed$estimate, -emp$estimate, tolerance = 1e-6)
  expect_equal(reversed$ci_upper, -emp$ci_lower, tolerance = 1e-6)
  z <- lavaan::cfa(paste(labels, "~~", labels, collapse = ";"), d,
                   orthogonal = TRUE)
  custom <- sem_fit_difference_ci(a, b, z)
  expect_equal(custom$estimate, emp$estimate, tolerance = 1e-6)
})

test_that("fit difference boundaries and data requirements remain explicit", {
  skip_if_not_installed("lavaan")
  m <- "f =~ x1+x2+x3+x4"
  p <- diag(4)*0.5 + 0.5
  dimnames(p) <- list(paste0("x", 1:4), paste0("x", 1:4))
  a <- lavaan::cfa(m, sample.cov = p, sample.nobs = 250)
  b <- lavaan::cfa("f =~ x1+x2+x3+x4; x1 ~~ x2", sample.cov = p,
                   sample.nobs = 250)
  x <- sem_fit_difference_ci(a, b, moment_covariance = "normal")
  expect_equal(x$estimate[1], 0)
  expect_identical(x$status[1], "rmsea_boundary")
  expect_true(is.na(x$ci_lower[1]))
  expect_error(sem_fit_difference_ci(a, b), "raw observations")
  m1 <- lavaan::cfa(m, data = lavaan::HolzingerSwineford1939)
  m2 <- lavaan::cfa(m, data = lavaan::HolzingerSwineford1939[-1, ])
  expect_error(sem_fit_difference_ci(m1, m2), class = "dmar_refusal")
  exact <- sem_fit_difference_ci(m1, m1)
  expect_equal(exact$estimate, c(0, 0))
  expect_true(all(is.na(exact$ci_upper)))
})
