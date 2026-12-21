test_that("selected duplicate column names cannot change the fitted variable", {
  dat <- data.frame(
    x = 1:9, x = 10:18, y = 2:10, m = 4:12,
    g = rep(1:3, each = 3), check.names = FALSE
  )
  bad <- function(expr) {
    condition <- expect_error(expr, class = "dmar_argument_invalid")
    expect_identical(condition[["columns"]], "x")
  }
  bad(mediate(dat, x = "x", m = "m", y = "y"))
  bad(ancova(dat, outcome = "y", treatment = "g", covariates = "x"))
  bad(mixed_anova(dat, outcome = "x", factor_A = "g"))
  bad(anova_within_two_way(dat, "y", "g", "x", "m"))
  bad(pairwise_within(dat, subject = "g", condition = "m", outcome = "x"))
  bad(plot_trajectories(dat, id = "g", time = "x", outcome = "y"))
  bad(analysis_of_change(dat, id = "g", time = "x", outcome = "y"))
  bad(mlmr(y ~ x, data = dat))
  expect_invisible(.dmar_check_column_names(dat, c("g", "m", "y")))
})
