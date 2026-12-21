test_that("lin_ccc() reproduces the Lin (1989) formula and decomposition", {
  withr::local_seed(113)
  x <- rnorm(40, 100, 15)
  y <- x + rnorm(40, 2, 5)
  res <- lin_ccc(x, y)
  expect_setequal(
    res$term,
    c(
      "ccc", "ci_lower", "ci_upper",
      "pearson_r", "C_b", "u", "v"
    )
  )
  ccc <- res$value[res$term == "ccc"]
  r <- res$value[res$term == "pearson_r"]
  c_b <- res$value[res$term == "C_b"]
  expect_equal(ccc, r*c_b, tolerance = 1e-6)
})

test_that("lin_ccc() CCC = 1 only at perfect agreement (y = x)", {
  withr::local_seed(113)
  x <- rnorm(40)
  expect_equal(suppressWarnings(lin_ccc(x, x))$value[1],
    1,
    tolerance = 1e-10
  )
})

test_that("lin_ccc() detects systematic offset (CCC < r)", {
  withr::local_seed(113)
  x <- rnorm(40)
  # y = x + 5: Pearson r = 1, CCC < 1 because of mean shift.
  res <- lin_ccc(x, x + 5)
  expect_equal(res$value[res$term == "pearson_r"], 1, tolerance = 1e-10)
  expect_lt(res$value[res$term == "ccc"], 1)
})

test_that("lin_ccc() CI bounds stay in [-1, 1]", {
  withr::local_seed(113)
  x <- rnorm(20)
  y <- x + rnorm(20, 0, 0.5)
  res <- suppressWarnings(lin_ccc(x, y))
  expect_gte(res$value[res$term == "ci_lower"], -1)
  expect_lte(res$value[res$term == "ci_upper"], 1)
})

test_that("lin_ccc() pins the help-page example on the Lin interval", {
  # DescTools::CCC(method_a, method_b, ci = "z-transform") gives est =
  # 0.9279709115, lwr.ci = 0.8706469494 and upr.ci = 0.9604286311 on these data
  # (DescTools 0.99.x). Check agreement to ten decimal places.
  withr::local_seed(113)
  method_a <- rnorm(40, mean = 100, sd = 15)
  method_b <- method_a + rnorm(40, mean = 2, sd = 5)
  res <- lin_ccc(method_a, method_b)
  expect_equal(res$value[res$term == "ccc"], 0.9279709115,
    tolerance = 1e-8
  )
  expect_equal(res$value[res$term == "ci_lower"], 0.8706469494,
    tolerance = 1e-8
  )
  expect_equal(res$value[res$term == "ci_upper"], 0.9604286311,
    tolerance = 1e-8
  )
})

test_that("lin_ccc() rejects the removed king_chinchilli method", {
  withr::local_seed(113)
  x <- rnorm(20)
  y <- x + rnorm(20, 0, 0.5)
  expect_error(lin_ccc(x, y, method = "king_chinchilli"), "\"lin\"",
    fixed = TRUE
  )
})

test_that("lin_ccc() interval covers at the nominal rate", {
  # Monte Carlo coverage complements the fast help-page reference above.
  skip_on_cran()
  withr::local_seed(4861)
  rho <- 0.5
  n <- 50
  G <- 2000
  cover <- logical(G)
  width <- numeric(G)
  for (g in seq_len(G)) {
    x <- rnorm(n)
    y <- rho*x + sqrt(1 - rho^2)*rnorm(n)
    # Equal means and unit variances, so the population CCC equals rho.
    res <- lin_ccc(x, y)
    lo <- res$value[res$term == "ci_lower"]
    hi <- res$value[res$term == "ci_upper"]
    cover[g] <- lo <= rho && rho <= hi
    width[g] <- hi - lo
  }
  # Nominal .95; binomial SE with G = 2000 is about 0.005. The removed
  # default measured 0.9815 coverage and 0.667 mean width in this cell.
  expect_gt(mean(cover), 0.93)
  expect_lt(mean(cover), 0.97)
  expect_lt(mean(width), 0.5)
})

test_that("Lin limits follow the Gaussian mean and covariance information", {
  # In coordinates (two means, var X, var Y, cov XY), sample means and
  # covariances are independent. Gaussian fourth moments give the lower block.
  x <- c(3, -2, 7, 0, 1, 3, 6, 2, -1, 4)
  y <- c(-2, 4, -3, 0, -2, 3, -7, 1, -3, 0)
  n <- length(x)
  s <- stats::cov(cbind(x, y))*(n - 1)/n
  a <- s[1, 1]
  b <- s[2, 2]
  cxy <- s[1, 2]
  d <- mean(x) - mean(y)
  den <- a + b + d^2
  theta <- 2*cxy/den
  grad <- c(-2*theta*d, 2*theta*d, -theta, -theta, 2)/den/(1 - theta^2)
  information_inverse <- matrix(0, 5, 5)
  information_inverse[1:2, 1:2] <- s
  information_inverse[3:5, 3:5] <- rbind(
    c(2*a^2, 2*cxy^2, 2*a*cxy),
    c(2*cxy^2, 2*b^2, 2*b*cxy),
    c(2*a*cxy, 2*b*cxy, a*b + cxy^2)
  )
  se <- sqrt(drop(crossprod(grad, information_inverse %*% grad))/(n - 2))
  bounds <- tanh(atanh(theta) + c(-1, 1)*stats::qnorm(0.975)*se)
  fit <- lin_ccc(x, y)
  expect_equal(fit$value[1:3], c(theta, bounds), tolerance = 1e-12)
  for (unit in c(1e-195, 1e175)) {
    expect_equal(lin_ccc(x*unit, y*unit)$value, fit$value, tolerance = 1e-12)
  }
  expect_equal(lin_ccc(y, x)$value[1:5], fit$value[1:5], tolerance = 1e-12)
  expect_warning(pos <- lin_ccc(x, x), class = "dmar_result_qualified")
  expect_equal(pos$value[1:3], c(1, -1, 1))
  expect_warning(neg <- lin_ccc(1:5, 5:1), class = "dmar_result_qualified")
  expect_equal(neg$value[1:3], c(-1, -1, 1))
  near <- lin_ccc(x, x + 1e-9*y)
  expect_true(all(is.finite(near$value)))
  expect_gt(near$value[2], 0.99)
})
