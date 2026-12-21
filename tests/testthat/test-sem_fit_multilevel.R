test_that("multilevel fit statistics use four level-specific refits", {
  skip_if_not_installed("lavaan")
  withr::local_seed(71364)
  group <- rep(seq_len(160), each = 12)
  a <- matrix(stats::rnorm(length(group)*4), ncol = 4)
  b <- matrix(stats::rnorm(160*4), ncol = 4)
  s <- diag(4)*0.45 + 0.55
  d <- data.frame(id = group, a %*% chol(s) + b[group, ] %*% chol(0.7*s))
  names(d)[-1] <- paste0("y", 1:4)
  x <- sem_fit_multilevel("fw =~ y1+y2+y3+y4", "fb =~ y1+y2+y3+y4", d, "id")
  expect_identical(x$level, c("within", "between"))
  expect_equal(x$multiplier, c(1760, 160))
  expect_equal(x$df, c(2, 2))
  expect_equal(x$baseline_df, c(6, 6))
  expect_equal(x$chisq[1], 0.4043308, tolerance = 1e-5)
  M <- attr(x, "fits")
  expect_equal(x$baseline_chisq[1],
               unname(lavaan::fitMeasures(M$within$baseline, "chisq")))
  expect_equal(x$rmsea, sqrt(pmax(0, x$chisq - x$df)/(x$multiplier*x$df)))
  R <- attr(x, "covariance_residuals")
  fit <- M$between$target
  target <- lavaan::lavInspect(fit, "sampstat")[[2]]$cov -
    lavaan::lavInspect(fit, "implied")[[2]]$cov
  expect_equal(R$between, target)
})

test_that("multilevel analysis identifies scope and just-identification", {
  skip_if_not_installed("lavaan")
  d <- lavaan::Demo.twolevel
  a <- "f =~ y1+y2+y3"
  b <- "g =~ y1+y2+y3"
  out <- sem_fit_multilevel(a, b, d, "cluster")
  expect_true(all(is.na(out$rmsea)) && all(is.na(out$p_value)))
  expect_error(sem_fit_multilevel(a, "g =~ y1+y2", d, "cluster"),
               "same observed variables")
  expect_error(sem_fit_multilevel("f =~ y1+w*y2+y3", "g =~ y1+w*y2+y3",
                                  d, "cluster"), "cross-level labels")
  d$y1[1] <- NA_real_
  expect_error(sem_fit_multilevel(a, b, d, "cluster"), "complete")
})
