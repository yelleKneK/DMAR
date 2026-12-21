test_that("the lightweight H1 screen agrees with full fit-measure refusals", {
  skip_if_not_installed("lavaan")
  withr::local_seed(113L)
  f <- stats::rnorm(60L)
  data <- as.data.frame(replicate(
    6L, 0.7*f + stats::rnorm(60, sd = sqrt(0.51))
  ))
  names(data) <- paste0("y", seq_len(6L))
  model <- "f =~ y1+y2+y3+y4+y5+y6"
  fit <- lavaan::cfa(model, data, std.lv = TRUE, missing = "ml")
  expect_true(sem_h1_eligibility(fit)$eligible)
  expect_identical(sem_h1_eligibility(fit)$reason, "passed_screen")
  listwise <- lavaan::cfa(model, data, std.lv = TRUE)
  expect_true(is.na(sem_h1_eligibility(listwise)$eligible))
  expect_identical(sem_h1_eligibility(listwise)$reason, "not_applicable")
  data[cbind(5:60, rep(1:6, length.out = 56L))] <- NA_real_
  fit <- lavaan::cfa(model, data, std.lv = TRUE, missing = "ml")
  full <- tryCatch(sem_fit_measures(fit), error = identity)
  expect_s3_class(full, "dmar_h1_unavailable")
  local_mocked_bindings(
    fitMeasures = function(...) {
      stop(
        "full indices evaluated"
      )
    },
    .package = "lavaan"
  )
  light <- sem_h1_eligibility(fit)
  expect_false(light$eligible)
  expect_identical(light$reason, full$code)
  expect_identical(light$message, conditionMessage(full))
  expect_error(sem_h1_eligibility("fit"), class = "dmar_argument_invalid")
})
