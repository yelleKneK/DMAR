test_that(
  "power_equivalence_md_plot() returns a ggplot with the expected attribute",
  {
    skip_if_not_installed("ggplot2")
    n <- c(12, 24, 40)
    nu <- c(10, 22, 38)
    p <- power_equivalence_md_plot(
      alpha_level = 0.05, logscale = FALSE,
      lower_bound = -0.2, upper_bound = 0.2, true_sd = 0.20,
      n_per_treatment = n, df_error = nu, subtitle = "test"
    )
    expect_s3_class(p, "ggplot")
    grid <- attr(p, "power_grid")
    expect_true(is.matrix(grid))
    expect_equal(nrow(grid), 201L)
    expect_equal(ncol(grid), length(n) + 1L)
    expect_equal(colnames(grid), c("true_effect", paste0("n=", n)))
    # First column should span [lower_bound, upper_bound].
    expect_equal(range(grid[, "true_effect"]), c(-0.2, 0.2))
  }
)

test_that("power_equivalence_md_plot() rejects mismatched n and nu lengths", {
  skip_if_not_installed("ggplot2")
  expect_error(
    power_equivalence_md_plot(0.05, FALSE, -0.2, 0.2, 0.20,
      n_per_treatment = c(12, 24), df_error = c(10)
    ),
    "same length"
  )
})

test_that(
  base::paste0(
    "power_equivalence_md_plot() takes the bounds on the original scale ",
    "and grids the true effect on it"
  ),
  {
    skip_if_not_installed("ggplot2")
    p <- power_equivalence_md_plot(
      alpha_level = 0.05, logscale = TRUE,
      lower_bound = 0.8, upper_bound = 1.25,
      true_sd = 0.20, n_per_treatment = c(18, 24),
      df_error = c(16, 22)
    )
    grid <- attr(p, "power_grid")
    expect_identical(colnames(grid), c("true_effect", "n=18", "n=24"))
    expect_equal(range(grid[, "true_effect"]), c(0.8, 1.25))
    j <- which.min(abs(grid[, "true_effect"] - 1.05))
    expect_equal(unname(grid[j, "n=18"]),
      tost_power_by_difference(
        0.05, log(0.8), log(1.25),
        log(grid[j, "true_effect"]), 0.20, 18,
        16
      ),
      tolerance = 1e-8
    )
  }
)
