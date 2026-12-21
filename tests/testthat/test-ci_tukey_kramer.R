test_that("ci_tukey_kramer() returns documented columns", {
  fit <- lm(weight ~ group, data = PlantGrowth)
  res <- ci_tukey_kramer(fit)
  expect_setequal(
    colnames(res),
    c(
      "contrast", "mean_difference", "se", "q_statistic",
      "ci_lower", "ci_upper", "p_adjusted", "conf_level", "result_id"
    )
  )
  expect_equal(nrow(res), 3) # Three possible pairs among three groups.
})

test_that(
  "ci_tukey_kramer() agrees with stats::TukeyHSD() on a balanced design",
  {
    fit <- aov(weight ~ group, data = PlantGrowth)
    res <- ci_tukey_kramer(fit)
    ref <- as.data.frame(stats::TukeyHSD(fit)$group)
    # Match row ordering by contrast label structure.
    expect_equal(sort(res$mean_difference), sort(ref$diff), tolerance = 1e-6)
  }
)

test_that("ci_tukey_kramer() vector / group interface matches lm interface", {
  fit <- lm(weight ~ group, data = PlantGrowth)
  r1 <- ci_tukey_kramer(fit)
  r2 <- ci_tukey_kramer(PlantGrowth$weight, group = PlantGrowth$group)
  expect_equal(r1$mean_difference, r2$mean_difference, tolerance = 1e-10)
})

test_that("ci_tukey_kramer() uses the exact studentized range at 2 error df", {
  skip_on_cran() # a spline of the range distribution for twenty means
  # Twenty groups, two of them with a second observation, so 2 error df.
  # Independent integration gives MS_E = 0.04031269637356. The 2 - 1 contrast
  # has standard error 0.1419730544391, q = 11.29198760883 and upper-tail
  # probability 0.1064739333761. The 99% quantile at 20 groups and 2 df is
  # 37.943462287637, compared with 44.526266 from qtukey().
  withr::local_seed(113)
  g <- factor(c(rep(1:20, each = 1), 1, 2))
  y <- rnorm(length(g)) + as.integer(g)/4
  out <- ci_tukey_kramer(y, g, conf_level = 0.99)
  r <- out[out$contrast == "2 - 1", ]
  expect_equal(r$se, 0.1419730544391, tolerance = 1e-10)
  expect_equal(r$q_statistic, 11.29198760883, tolerance = 1e-10)
  expect_equal(r$p_adjusted, 0.1064739333761, tolerance = 1e-7)
  expect_equal((r$ci_upper - r$ci_lower)/2, 37.943462287637*r$se,
    tolerance = 1e-8
  )
})
