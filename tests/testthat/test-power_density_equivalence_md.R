test_that(
  "power_density_equivalence_md() returns a tidy two-column data.frame",
  {
    res <- power_density_equivalence_md(
      sd_values = c(0.05, 0.10, 0.20),
      alpha_level = 0.05, lower_bound = -0.2, upper_bound = 0.2,
      true_effect = 0.05,
      true_sd = 0.20, n_per_treatment = 24, df_error = 22
    )
    expect_s3_class(res, "data.frame")
    expect_named(res, c("sd_values", "power_density"))
    expect_equal(nrow(res), 3L)
    expect_equal(res$sd_values, c(0.05, 0.10, 0.20))
    expect_true(all(res$power_density >= 0))
  }
)
