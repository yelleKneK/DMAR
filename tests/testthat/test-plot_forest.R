test_that("plot_forest() returns a ggplot with study and pooled rows", {
  skip_if_not_installed("ggplot2")
  d <- teacher_expectancy$d
  ne <- teacher_expectancy$n_experimental
  nc <- teacher_expectancy$n_control
  vi <- (ne + nc)/(ne*nc) + (d^2)/(2*(ne + nc))
  p <- plot_forest(d, vi, labels = teacher_expectancy$author)
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 19 + 1) # studies + pooled row
  expect_true("Random effects" %in% p$data$label)
  # Fixed effect variant labels its pooled row accordingly.
  pf <- plot_forest(d, vi, method = "fe")
  expect_true("Common effect" %in% pf$data$label)
})

test_that("plot_forest() validates labels", {
  skip_if_not_installed("ggplot2")
  expect_error(
    plot_forest(c(0.2, 0.3), c(0.01, 0.02), labels = "one"),
    "one label per study"
  )
})

test_that("the @examples data are genuinely heterogeneous", {
  # The example promises a prediction interval visibly wider than the
  # confidence interval; hold the example's simulated studies to that.
  withr::local_seed(113)
  k <- 12
  n <- sample(20:100, k)
  theta <- rnorm(k, mean = 0.4, sd = 0.35)
  d <- rnorm(k, mean = theta, sd = sqrt(2/n))
  v <- 2/n + (d^2)/(4*n)
  fit <- meta_es(d, v)
  tau2 <- fit$value[fit$term == "tau2"]
  ci_width <- fit$value[fit$term == "ci_upper"] -
    fit$value[fit$term == "ci_lower"]
  pi_width <- fit$value[fit$term == "prediction_upper"] -
    fit$value[fit$term == "prediction_lower"]
  expect_gt(tau2, 0)
  expect_gt(pi_width/ci_width, 1.3)
})

test_that("plot_forest() draws intervals without deprecated ggplot2 geoms", {
  skip_if_not_installed("ggplot2")
  withr::local_seed(113)
  k <- 12
  n <- sample(20:100, k)
  theta <- rnorm(k, mean = 0.4, sd = 0.35)
  d <- rnorm(k, mean = theta, sd = sqrt(2/n))
  v <- 2/n + (d^2)/(4*n)
  expect_silent({
    p <- plot_forest(d, v)
    built <- ggplot2::ggplot_build(p)
  })
  geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1L))
  expect_false("GeomErrorbarh" %in% geoms)
  expect_true("GeomErrorbar" %in% geoms)
})

test_that(
  base::paste0(
    "plot_forest() passes the zero standard error warning through and ",
    "still draws"
  ),
  {
    skip_if_not_installed("ggplot2")
    w <- expect_warning(p <- plot_forest(rep(0.5, 4), rep(0.04, 4)),
      class = "dmar_meta_hk_zero_se"
    )
    # The warning is meta_es()'s, with the conventional interval it states.
    expect_equal(w$se_conventional, 0.1)
    expect_equal(c(w$lower_conventional, w$upper_conventional),
      c(0.3040036, 0.6959964),
      tolerance = 1e-7
    )
    expect_match(conditionMessage(w), "normal interval 0.304 to 0.696",
      fixed = TRUE
    )
    expect_s3_class(p, "ggplot")
    expect_no_warning(built <- ggplot2::ggplot_build(p))
    expect_equal(nrow(p$data), 4 + 1)
    # The pooled row is a point: its limits equal the estimate.
    pooled <- p$data[p$data$pooled, ]
    expect_equal(c(pooled$lower, pooled$upper), c(0.5, 0.5))
  }
)
