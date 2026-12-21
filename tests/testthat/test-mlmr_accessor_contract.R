test_that("the fitted regression accessors check options and fields", {
  skip_if_not_installed("lavaan")
  fits <- list(
    mlmr(mpg ~ wt + hp, mtcars, ci_method = "wald", effect_sizes = FALSE),
    mlmr_mv(cbind(mpg, disp) ~ wt + hp, mtcars,
      ci_method = "wald", effect_sizes = FALSE
    )
  )
  for (fit in fits) {
    methods <- list(
      coef, vcov, nobs, logLik, fitted, residuals, formula,
      predict, summary, generics::glance, generics::tidy
    )
    if (inherits(fit, "mlmr")) methods <- c(methods, list(model.matrix))
    for (access in methods) {
      err <- expect_error(access(fit, unsupported_option = 1),
        class = "dmar_argument_invalid"
      )
      expect_identical(err[["arg"]], "unsupported_option")
    }
    expect_identical(summary(fit, digits = 3, maxsum = 7), summary(fit))
    expect_error(generics::tidy(fit, conf_int = matrix(TRUE)),
      class = "dmar_argument_invalid"
    )
    expect_error(generics::tidy(fit, standardized = c(TRUE, FALSE)),
      class = "dmar_argument_invalid"
    )
    duplicate <- data.frame(wt = 3, hp = 110, wt = 7, check.names = FALSE)
    expect_error(predict(fit, newdata = duplicate), "wt",
      class = "dmar_argument_invalid"
    )
    # The formula environment holds a different wt. A missing predictor
    # would otherwise produce plausible-looking predictions for other data.
    wt <- mtcars[["wt"]] + 100
    err <- expect_error(predict(fit, newdata = list(hp = mtcars[["hp"]])),
      "Missing wt",
      class = "dmar_argument_invalid"
    )
    expect_identical(err[["columns"]], "wt")
    expect_error(
      generics::tidy(fit, conf_int = TRUE, conf_level = matrix(
        0.95
      )),
      class = "dmar_argument_invalid"
    )
    broken <- fit
    broken[["coefficients"]] <- NULL
    expect_error(coef(broken), "coefficients", class = "dmar_result_invalid")
    broken <- fit
    names(broken)[names(broken) == "xlevels"] <- "coefficients"
    expect_error(coef(broken), "Repeated coefficients",
      class = "dmar_result_invalid"
    )
  }
})

test_that("coefficient intervals retain the reporting record from each fit", {
  skip_if_not_installed("lavaan")
  fit <- mlmr(mpg ~ wt + hp, mtcars, ci_method = "wald", conf_level = 0.9)
  other <- mlmr(mpg ~ wt + hp, mtcars, ci_method = "wald", conf_level = 0.95)
  mv <- mlmr_mv(cbind(mpg, disp) ~ wt + hp, mtcars, ci_method = "wald")
  for (model in list(fit, other, mv)) {
    original <- model[["coef_table"]]
    tidy <- generics::tidy(model, conf_int = TRUE)
    expect_identical(tidy[["result_id"]], original[["result_id"]])
    expect_identical(
      tidy[["result_id"]],
      generics::tidy(model,
        conf_int = TRUE,
        standardized = TRUE
      )[["result_id"]]
    )
    expect_identical(tidy[["ci_method"]], rep("wald", nrow(original)))
    expect_identical(tidy[["conf_level"]], rep(
      model[["conf_level"]],
      nrow(original)
    ))
    expect_identical(results_sentence(tidy[2L, ]), results_sentence(
      original[2L, ]
    ))
    expect_identical(
      results_sentence(as.data.frame(model)[2L, ]),
      results_sentence(original[2L, ])
    )
    broken <- model
    broken[["coef_table"]][["ci_lower"]][1L] <- 0
    expect_error(generics::tidy(broken, conf_int = TRUE),
      class = "dmar_result_invalid"
    )
    expect_error(format(broken[["coef_table"]]), class = "dmar_result_invalid")
    broken <- model
    broken[["coef_table"]][["estimate"]] <- NULL
    expect_error(as.data.frame(broken), "estimate",
      class = "dmar_result_invalid"
    )
  }
  a <- generics::tidy(fit, conf_int = TRUE)
  b <- generics::tidy(other, conf_int = TRUE)
  for (stack in list(rbind(a, b), rbind(b, a))) {
    rows <- stack[stack[["result_id"]] == a[["result_id"]][1L], ]
    expect_identical(results_sentence(rows[2L, ]), results_sentence(a[2L, ]))
  }
  fit[["coef_table"]] <- other[["coef_table"]]
  expect_error(generics::tidy(fit, conf_int = TRUE),
    class = "dmar_result_invalid"
  )
})


test_that("a transformation constant can come from the formula environment", {
  skip_if_not_installed("lavaan")
  divisor <- 10
  data <- mtcars
  f <- mpg ~ I(wt/divisor) + hp
  model <- mlmr(f, data, ci_method = "wald", effect_sizes = FALSE)
  id <- c(1L, 3L)
  newdata <- data[id, c("wt", "hp")]
  expect_equal(unname(predict(model, newdata)),
    unname(predict(lm(f, data), newdata)),
    tolerance = 1e-7
  )
  expect_error(predict(model, newdata["hp"]), "Missing wt",
    class = "dmar_argument_invalid"
  )
})
