# A standard deviation, a standard error, a sum of squares, and a sample
# size are positive by definition. Each function below computes with one of
# them under a square root of a ratio, or as a divisor, so a value of zero
# or below would reverse the limits, make them infinite, or return a number
# that looks like a result. It is refused by name.

refused <- function(expr, arg) {
  cnd <- tryCatch(expr, error = function(e) e)
  expect_s3_class(cnd, "dmar_argument_invalid")
  expect_identical(cnd[["arg"]], arg)
  expect_match(conditionMessage(cnd), paste0("'", arg, "'"), fixed = TRUE)
}

ancova_call <- function(fn, ...) {
  args <- utils::modifyList(
    list(
      adj_means = c(7.5, 12, 14), s_ancova = sqrt(29),
      c_weights = c(1, -1, 0), n_per_group = 10,
      cov_means = c(17, 17.7, 17.4), SS_within_X = 752.5
    ),
    list(...),
    keep.null = FALSE
  )
  do.call(fn, args)
}

test_that("SS_within_X has one rule in ci_c_ancova() and ci_sc_ancova()", {
  for (fn in list(ci_c_ancova, ci_sc_ancova)) {
    for (bad in list(0, -752.5, Inf, c(752.5, 700), "752.5", NA_real_)) {
      refused(ancova_call(fn, SS_within_X = bad), "SS_within_X")
    }
    # modifyList() drops an element set to NULL, so the argument is missing.
    refused(ancova_call(fn, SS_within_X = NULL), "SS_within_X")
    refused(ancova_call(fn, cov_means = NULL), "cov_means")
    refused(ancova_call(fn, cov_means = c(17, NA, 17.4)), "cov_means")
    refused(ancova_call(fn, n_per_group = -10), "n_per_group")
    refused(ancova_call(fn, n_per_group = c(10, 0, 10)), "n_per_group")
    cnd <- tryCatch(
      ancova_call(fn, cov_means = c(17, 17.7)),
      error = function(e) e
    )
    expect_s3_class(cnd, "dmar_argument_invalid")
    expect_identical(cnd[["arg"]], c("c_weights", "cov_means"))
  }
})

test_that("the ANCOVA limits are those of the textbook standard error", {
  # Maxwell, Delaney, and Kelley (2027, ch. 9): the standard error of the
  # contrast is s_ancova times sqrt(sum(c^2/n) + (sum(c*Xbar))^2/SS_within_X).
  se <- sqrt(29)*sqrt(2/10 + (17 - 17.7)^2/752.5)
  half <- qt(0.975, df = 30 - 3 - 1)*se
  out <- ancova_call(ci_c_ancova)
  expect_equal(out[["value"]], c(-4.5 - half, -4.5, -4.5 + half))
  std <- ancova_call(ci_sc_ancova)
  multiplier <- se/sqrt(29)
  limits <- ci_nc_t(ncp = -4.5/se, df = 26, conf_level = 0.95)
  expect_equal(
    std[["value"]][std[["term"]] == "ci_lower"],
    limits[["value"]][limits[["term"]] == "ci_lower"]*multiplier
  )
})

test_that("a Bryant-Paulson interval refuses a group size of zero", {
  refused(
    ci_c_ancova_bp(
      adj_means = c(7.5, 12, 14), s_ancova = sqrt(29),
      n_per_group = c(10, 0, 10)
    ),
    "n_per_group"
  )
})

test_that("intervals refuse a standard error or sample size of zero or below", {
  for (fn in list(ci_c, ci_sc)) {
    for (bad in list(-5, 0, c(5, -5))) {
      refused(
        fn(
          means = c(4, 3), s_anova = 1, c_weights = c(1, -1),
          n_per_group = bad
        ),
        "n_per_group"
      )
    }
  }
  for (bad in c(-0.16, 0)) {
    refused(
      ci_reg_coef(reg_coef_j = 0.6, se_reg_coef_j = bad, N = 30, p = 3),
      "se_reg_coef_j"
    )
    refused(
      ci_src(std_reg_coef_j = 0.6, se_std_reg_coef_j = bad, N = 30, p = 3),
      "se_std_reg_coef_j"
    )
  }
  refused(ci_smd(smd = 0.5, n_1 = 0, n_2 = 30), "n_1")
  refused(ci_smd(smd = 0.5, n_1 = 30, n_2 = -30), "n_2")
  refused(ci_smd_c(smd_c = 0.5, n_C = 30, n_E = 0), "n_E")
})

test_that("estimates refuse a negative standard deviation or sample size", {
  refused(smd(mean_1 = 5, mean_2 = 4, s = -2), "s")
  refused(smd(mean_1 = 5, mean_2 = 4, s_1 = -2, s_2 = 2, n_1 = 9, n_2 = 9),
          "s_1")
  refused(smd_c(mean_T = 5, mean_C = 4, s_C = -2), "s_C")
  refused(expected_R2(true_R2 = 0.3, N = -100, p = 3), "N")
  refused(var_R2(true_R2 = 0.3, N = 0, p = 3), "N")
  refused(signal_to_noise_R2(R2 = 0.3, N = -100, p = 3), "N")
})

test_that("planners refuse a negative variance and keep zero", {
  plan <- function(error) {
    ss_aipe_pcm(
      true_var_trend = 0.003, true_var_error = error, duration = 4,
      frequency = 1, width = 0.025
    )
  }
  refused(plan(-0.0262), "true_var_error")
  expect_gt(plan(0)[["value"]][1], 1)
  power <- function(error) {
    ss_power_pcm(
      true_std_reg_coef = -0.4, true_var_trend = 0.003,
      true_var_error = error, frequency = 1, duration = 4,
      desired_power = 0.8
    )
  }
  refused(power(-0.0262), "true_var_error")
  expect_gt(power(0)[["value"]][1], 1)
  refused(
    ss_power_reg_coef(
      true_reg_coef_j = 0.1, true_sd_X = -1, true_sd_Y = 1,
      true_R2_Y_X = 0.3, true_R2_j_X_without_j = 0.1, p = 5
    ),
    "true_sd_X"
  )
})

test_that("a missing value is left to the function that receives it", {
  expect_true(is.na(ci_c(
    means = c(4, 3), s_anova = 1, c_weights = c(1, -1),
    n_per_group = NA_real_
  )[["value"]][1]))
})
