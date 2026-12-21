test_that("average and instantaneous change use the fitted trajectory", {
  data <- expand.grid(id = c("one", "two"), time = 0:6)
  data$y <- with(data, (1 + (id == "two"))*time^3 + 0.02*cos(time))
  fit <- analysis_of_change(data, id = "id", time = "time", outcome = "y",
                            model = "polynomial", order = 3L)
  coef <- attr(fit, "per_unit_estimates")
  # Independent cubic divided difference over [1, 3] and derivative at 2.
  expect_equal(average_rate_of_change(fit, 1, 3)$estimate,
               unname(coef[, 2L] + 4*coef[, 3L] + 13*coef[, 4L]))
  expect_equal(average_rate_of_change(fit, 2)$estimate,
               unname(coef[, 2L] + 4*coef[, 3L] + 12*coef[, 4L]))
  expect_identical(average_rate_of_change(fit, 2)$unit, c("one", "two"))
  expect_equal(average_rate_of_change(fit, 1, 3, "mean_units")$estimate,
               mean(average_rate_of_change(fit, 1, 3)$estimate))
  expect_error(average_rate_of_change(fit, 1, 1), class = "dmar_refusal")
})
test_that("nonlinear instantaneous changes match numerical derivatives", {
  curves <- list(
    negative_exponential = c(alpha = 8, zeta = -4, gamma = 0.3),
    logistic = c(alpha = 8, beta = 1, gamma = 0.3, zeta = 2),
    gompertz = c(alpha = 8, beta = 1, gamma = 0.3, zeta = 2),
    richards = c(alpha = 8, beta = 1, gamma = 0.3, delta = 0.8, zeta = 2)
  )
  for (model in names(curves)) {
    p <- curves[[model]]
    f <- data.frame(term = names(p), estimate = unname(p))
    attr(f, "model") <- model
    attr(f, "per_unit_estimates") <- rbind(unit = p)
    fun <- .growth_curves[[model]]$mean
    expected <- (fun(1.00001, p) - fun(0.99999, p))/0.00002
    expect_equal(average_rate_of_change(f, 1)$estimate, expected,
                 tolerance = 1e-8)
    expect_equal(average_rate_of_change(f, 0, 2)$estimate,
                 (fun(2, p) - fun(0, p))/2)
  }
})
