test_that(
  base::paste0(
    "plot_trajectories_fitted() returns a ggplot with a quality_of_fit ",
    "attribute (lme)"
  ),
  {
    skip_if_not_installed("ggplot2")
    skip_if_not_installed("nlme")
    fm <- nlme::lme(distance ~ age,
      random = ~ age | Subject,
      data = nlme::Orthodont
    )
    p <- plot_trajectories_fitted(fm)
    expect_s3_class(p, "ggplot")
    qof <- attr(p, "quality_of_fit")
    expect_s3_class(qof, "data.frame")
    expect_named(qof, c("Subject", "r_squared", "rmse"))
    expect_equal(nrow(qof), length(unique(nlme::Orthodont$Subject)))
  }
)

test_that("plot_trajectories_fitted() works on an lmerMod fit (sleepstudy)", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("lme4")
  fm <- lme4::lmer(Reaction ~ Days + (Days | Subject),
    data = lme4::sleepstudy
  )
  p <- plot_trajectories_fitted(fm)
  expect_s3_class(p, "ggplot")
  qof <- attr(p, "quality_of_fit")
  expect_equal(nrow(qof), length(unique(lme4::sleepstudy$Subject)))
  # All R^2 values should be in [0, 1].
  expect_true(all(qof$r_squared >= 0 & qof$r_squared <= 1))
  # RMSE is non-negative.
  expect_true(all(qof$rmse >= 0))
})

test_that(
  "plot_trajectories_fitted() per-subject R^2 matches a hand calculation",
  {
    skip_if_not_installed("ggplot2")
    skip_if_not_installed("lme4")
    fm <- lme4::lmer(Reaction ~ Days + (Days | Subject),
      data = lme4::sleepstudy
    )
    p <- plot_trajectories_fitted(fm)
    qof <- attr(p, "quality_of_fit")

    # Hand-compute for one subject from fitted() and observed.
    d <- lme4::sleepstudy
    yhat <- fitted(fm)
    s1 <- d$Subject == levels(d$Subject)[1]
    expected_R2 <- cor(d$Reaction[s1], yhat[s1])^2
    expected_rmse <- sqrt(mean((d$Reaction[s1] - yhat[s1])^2))
    row <- qof[as.character(qof$Subject) == levels(d$Subject)[1], ]
    expect_equal(row$r_squared, expected_R2, tolerance = 1e-8)
    expect_equal(row$rmse, expected_rmse, tolerance = 1e-8)
  }
)

test_that("plot_trajectories_fitted() rejects unsupported model classes", {
  skip_if_not_installed("ggplot2")
  fit <- lm(mpg ~ wt, data = mtcars)
  expect_error(plot_trajectories_fitted(fit), "lme.*nlme|lmer")
})

test_that("plot_trajectories_fitted() respects the n_random subset", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("lme4")
  fm <- lme4::lmer(Reaction ~ Days + (Days | Subject),
    data = lme4::sleepstudy
  )
  p <- plot_trajectories_fitted(fm, n_random = 5)
  qof <- attr(p, "quality_of_fit")
  # quality_of_fit is computed for ALL subjects; only the plot is subset.
  # The plot data should have 5 unique subjects.
  obs_layer <- p$layers[[1]]$data # geom_point layer
  expect_equal(length(unique(obs_layer$Subject)), 5L)
})

test_that(
  base::paste0(
    "plot_trajectories_fitted() seed makes the n_random draw reproducible ",
    "and leaves the RNG state alone"
  ),
  {
    skip_if_not_installed("ggplot2")
    skip_if_not_installed("nlme")
    fm <- nlme::lme(distance ~ age,
      random = ~ age | Subject,
      data = nlme::Orthodont
    )
    withr::local_seed(1)
    before <- get(".Random.seed", envir = globalenv())
    p1 <- plot_trajectories_fitted(fm, n_random = 4, seed = 113)
    expect_identical(get(".Random.seed", envir = globalenv()), before)
    p2 <- plot_trajectories_fitted(fm, n_random = 4, seed = 113)
    q1 <- attr(p1, "quality_of_fit")
    q2 <- attr(p2, "quality_of_fit")
    expect_identical(as.character(q1$Subject), as.character(q2$Subject))
    expect_equal(nrow(q1), 4L)
  }
)
