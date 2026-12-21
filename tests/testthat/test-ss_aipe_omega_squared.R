test_that(
  "ss_aipe_omega_squared() returns documented rows and width <= target",
  {
    skip_on_cran()
    # The search passes through sample sizes at which ci_nc_F() clamps the
    # lower limit, silently; the interval at the plan is not clamped.
    expect_silent(res <- ss_aipe_omega_squared(
      true_omega_squared = 0.10,
      df_effect = 2, width = 0.10
    ))
    expect_true(all(c(
      "necessary_N", "expected_width",
      "true_omega_squared", "df_effect",
      "width", "conf_level"
    ) %in% res$term))
    expect_lte(res$value[res$term == "expected_width"], 0.10 + 1e-6)
  }
)

test_that("ss_aipe_omega_squared() assurance inflates the sample size", {
  skip_on_cran()
  res_50 <- suppressMessages(
    ss_aipe_omega_squared(
      true_omega_squared = 0.10,
      df_effect = 2, width = 0.10
    )
  )
  res_80 <- suppressMessages(
    ss_aipe_omega_squared(
      true_omega_squared = 0.10,
      df_effect = 2, width = 0.10,
      assurance = 0.80
    )
  )
  expect_gt(res_80$value[1], res_50$value[1])
})

test_that("ss_aipe_omega_squared() rejects bad inputs", {
  expect_error(
    ss_aipe_omega_squared(
      true_omega_squared = 1.2,
      df_effect = 2, width = 0.1
    ),
    "in \\[0, 1\\)"
  )
  expect_error(
    ss_aipe_omega_squared(
      true_omega_squared = 0.1,
      df_effect = 0, width = 0.1
    ),
    ">="
  )
})

test_that(
  base::paste0(
    "ss_aipe_omega_squared() warns about the clamp only when the planned ",
    "interval is clamped"
  ),
  {
    skip_on_cran()
    # At the plan of 54 the F implied by omega squared = .02 with 3 and 50
    # degrees of freedom is below the central critical value, so the lower
    # limit is 0.
    w <- tryCatch(
      ss_aipe_omega_squared(
        true_omega_squared = 0.02,
        df_effect = 3, width = 0.2
      ),
      warning = function(w) w
    )
    expect_s3_class(w, "dmar_nc_F_clamp")
    expect_identical(w$N, 54)
    expect_match(conditionMessage(w), "at the returned sample size, N = 54",
      fixed = TRUE
    )
    res <- suppressWarnings(ss_aipe_omega_squared(
      true_omega_squared = 0.02,
      df_effect = 3, width = 0.2
    ))
    expect_identical(res$value[res$term == "necessary_N"], 54)
  }
)
