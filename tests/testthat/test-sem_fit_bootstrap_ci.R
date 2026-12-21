test_that("YHY intervals count draws and retain the caller's random stream", {
  skip_if_not_installed("lavaan")
  model <- "a =~ x1+x2+x3; b =~ x4+x5+x6"
  fit <- lavaan::cfa(model, lavaan::HolzingerSwineford1939)
  withr::local_seed(77)
  before <- .Random.seed
  x <- suppressWarnings(sem_fit_bootstrap_ci(fit, 100, 0.80, seed = 217))
  expect_identical(.Random.seed, before)
  expect_equal(x$estimate, unname(lavaan::fitMeasures(fit, c("rmsea", "cfi"))),
               ignore_attr = TRUE)
  expect_true(all(is.finite(x$ci_lower)))
  expect_true(all(x$ci_upper >= x$ci_lower))
  expect_identical(attr(x, "bootstrap")$attempted, 100L)
  expect_lte(attr(x, "bootstrap")$usable, 100L)
})

test_that("inverse CFI refits two pairs on a common scale", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939[paste0("x", 1:4)]
  model <- "x1~~x2; x3~~x4; x1~~x1; x2~~x2; x3~~x3; x4~~x4"
  fit <- function(data) {
    lavaan::sem(model, data, auto.cov.y = FALSE, likelihood = "wishart")
  }
  inverse <- function(f) {
    sem_fit_bootstrap_ci(f, B = 100L, conf_level = 0.80, seed = 734L,
                         method = "inverse_cfi")
  }
  withr::local_seed(200)
  before <- .Random.seed
  x <- inverse(fit(d))
  expect_identical(.Random.seed, before)
  # Direct case refits of both models and independent tail inversion.
  expect_equal(c(x$ci_lower, x$ci_upper), c(0.16923898, 0.3158594),
               tolerance = 2e-5)
  expect_equal(attr(x, "method")$observed, 0.7780362, tolerance = 1e-5)
  expect_identical(attr(x, "bootstrap")$confidence_set, "interval")
  expect_match(paste(capture.output(print(x)), collapse = " "), "100 returned")
  expect_true(all(attr(x, "bootstrap")$path$used == 100))
  transformed <- as.data.frame(sweep(as.matrix(d), 2, c(3, -0.5, 2, 0.25), "*"))
  y <- inverse(fit(transformed))
  expect_equal(y$ci_lower, x$ci_lower, tolerance = 1e-8)
  expect_equal(y$ci_upper, x$ci_upper, tolerance = 1e-8)
  other <- lavaan::cfa("a=~x1+x2+x3+x4", d, likelihood = "wishart")
  expect_error(inverse(other), class = "dmar_unsupported_model")
  d[1L, 1L] <- NA_real_
  expect_error(inverse(fit(d)), class = "dmar_unsupported_model")
})
