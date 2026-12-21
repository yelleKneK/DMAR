test_that("both RMSEA curves reproduce the corresponding planner", {
  skip_if_not_installed("ggplot2")
  for (null in c(0, 0.08)) {
    p <- ss_power_sem(df = 25, null_rmsea = null, true_rmsea = 0.05,
                      desired_power = 0.80)
    n <- p$value[p$term == "necessary_N"]
    fig <- plot_sem_fit_design(c(n, n - 1), df = 25, null_rmsea = null,
                               true_rmsea = 0.05)
    expect_s3_class(fig, "ggplot")
    expect_equal(fig$data$value[fig$data$quantity == "Power"][2],
                 p$value[p$term == "actual_power"])
    expect_lt(fig$data$value[fig$data$quantity == "Power"][1], 0.80)
    expect_gte(fig$data$value[fig$data$quantity == "Power"][2], 0.80)
  }
  plan <- ss_aipe_rmsea(true_rmsea = 0.045, df = 5, width = 0.06)
  n <- plan$value[plan$term == "necessary_N"]
  fig <- plot_sem_fit_design(c(n - 1, n), 5, 0.045, null_rmsea = 0.045)
  widths <- fig$data$value[fig$data$quantity == "RMSEA interval width"]
  expect_gt(widths[1], 0.06)
  expect_lte(widths[2], 0.06)
  expect_equal(tail(fig$data$value, 2), rep(0.05, 2))
  expect_error(plot_sem_fit_design(1.5, 5, 0.05), class = "dmar_refusal")
})
