test_that("ss_power_c_ancova() returns a tidy data.frame", {
  res <- ss_power_c_ancova(
    true_contrast = 1.5, c_weights = c(1, -1),
    true_sd = 2, true_cor = 0.3
  )
  expect_s3_class(res, "data.frame")
  expect_named(res, c("term", "value", "result_id"))
  expect_true(all(c(
    "necessary_n_per_group", "actual_power",
    "noncentral_t_parm"
  ) %in% res$term))
})

test_that("ss_power_c_ancova() reaches desired_power at the returned n", {
  res <- ss_power_c_ancova(
    true_contrast = 1.5, c_weights = c(1, -1),
    true_sd = 2, true_cor = 0.3, desired_power = 0.85
  )
  expect_gte(res$value[res$term == "actual_power"], 0.85 - 1e-6)
})

test_that(
  base::paste0(
    "ss_power_c_ancova() necessary_n shrinks as true_cor grows (covariate ",
    "adjustment helps)"
  ),
  {
    low_rho <- ss_power_c_ancova(
      true_contrast = 1.5, c_weights = c(1, -1),
      true_sd = 2, true_cor = 0.10
    )$value[1]
    high_rho <- ss_power_c_ancova(
      true_contrast = 1.5, c_weights = c(1, -1),
      true_sd = 2, true_cor = 0.70
    )$value[1]
    expect_lt(high_rho, low_rho)
  }
)

test_that(
  base::paste0(
    "ss_power_c_ancova() with true_cor = 0 returns a value at or near ss_",
    "power_c()"
  ),
  {
    ancova_rho_0 <- ss_power_c_ancova(
      true_contrast = 1.5, c_weights = c(1, -1),
      true_sd = 2, true_cor = 0
    )$value[1]
    anova_only <- ss_power_c(
      true_contrast = 1.5, c_weights = c(1, -1),
      true_sd = 2
    )$value[1]
    # ANCOVA at true_cor = 0 loses one df relative to ANOVA, so the ANCOVA n
    # should be at most one or two larger -- not smaller.
    expect_gte(ancova_rho_0, anova_only - 1)
    expect_lt(ancova_rho_0, anova_only + 5)
  }
)

test_that(
  "ss_power_c_ancova returns the true minimum sample size",
  {
    pw <- function(n) {
      r <- ss_power_c_ancova(
        true_contrast = 0.6, c_weights = c(1, -1),
        true_sd = 1, true_cor = 0.3, specified_n_per_group = n
      )
      r[["value"]][r[["term"]] == "actual_power"]
    }
    target <- pw(2) - 1e-4
    r <- ss_power_c_ancova(
      true_contrast = 0.6, c_weights = c(1, -1), true_sd = 1,
      true_cor = 0.3, desired_power = target
    )
    expect_equal(r$value[r$term == "necessary_n_per_group"], 2)
  }
)
