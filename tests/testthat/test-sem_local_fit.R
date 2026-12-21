test_that("local SEM diagnostics retain direction and planned families", {
  skip_if_not_installed("lavaan")
  model <- "visual =~ x1 + x2 + x3
            textual =~ x4 + x5 + x6
            speed =~ x7 + x8 + x9"
  f <- lavaan::cfa(model, data = lavaan::HolzingerSwineford1939)
  paths <- data.frame(lhs = c("visual", "x8"), op = c("=~", "~~"),
                      rhs = c("x9", "x7"))
  out <- sem_local_fit(f, paths)
  expect_equal(nrow(out$residuals), 36L)
  r <- lavaan::lavResiduals(f, type = "cor.bentler", summary = FALSE,
                            se = TRUE, h1_acov = "unstructured")
  pair <- out$residuals[out$residuals$lhs == "x1" & out$residuals$rhs == "x9", ]
  expect_equal(pair$residual, as.numeric(r$cov["x1", "x9"]))
  expect_equal(pair$se, as.numeric(r$cov.se["x1", "x9"]))
  expect_equal(pair$ci_upper, pair$residual + qnorm(0.975)*pair$se)
  expect_equal(out$candidates$mi, c(36.411, 34.145), tolerance = 0.0001)
  expect_equal(out$candidates$epc, c(0.577, 0.536), tolerance = 0.001)
  expect_equal(out$candidates$p_holm, p.adjust(out$candidates$p_value, "holm"))
  expect_identical(out$candidates[1:3], paths)
  expect_null(sem_local_fit(f)$candidates)
  expect_error(sem_local_fit(f, data.frame(lhs = "x1", op = "~~", rhs = "x1")),
               class = "dmar_refusal")
  expect_error(sem_local_fit(f, data.frame(lhs = "visual", op = "=~",
                                           rhs = "x1")), "fixed at zero")
  expect_error(sem_local_fit(f, rbind(paths, paths)), "distinct")
})

test_that("a known omitted residual covariance has the correct direction", {
  skip_if_not_installed("lavaan")
  loading <- matrix(c(0.7, 0.8, 0.75, 0.65, 0.5), ncol = 1)
  S <- tcrossprod(loading) + diag(1 - loading[, 1]^2)
  S[1, 2] <- S[2, 1] <- S[1, 2] + 0.14
  dimnames(S) <- list(paste0("y", 1:5), paste0("y", 1:5))
  m <- "f =~ y1 + y2 + y3 + y4 + y5"
  restricted <- lavaan::cfa(m, sample.cov = S, sample.nobs = 1000)
  unrestricted <- lavaan::cfa(paste(m, "y1 ~~ y2", sep = "\n"),
                              sample.cov = S, sample.nobs = 1000)
  x <- sem_local_fit(restricted,
                     data.frame(lhs = "y1", op = "~~", rhs = "y2"))
  actual <- lavaan::parameterEstimates(unrestricted)
  value <- actual$est[actual$lhs == "y1" & actual$rhs == "y2"]
  expect_gt(x$candidates$mi, 10)
  expect_gt(x$candidates$epc, 0)
  expect_lt(abs(x$candidates$epc - value), 0.04)
  expect_equal(value, 0.14*999/1000, tolerance = 1e-4)
})
