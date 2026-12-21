test_that("plot_trajectories() returns a ggplot object", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("nlme")
  d <- nlme::Orthodont
  p <- plot_trajectories(d,
    id = "Subject", time = "age",
    outcome = "distance", group = "Sex"
  )
  expect_s3_class(p, "ggplot")
})

test_that("plot_trajectories() facet=TRUE adds a FacetWrap layer", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("nlme")
  d <- nlme::Orthodont
  p <- plot_trajectories(d,
    id = "Subject", time = "age",
    outcome = "distance", facet = TRUE
  )
  expect_true(inherits(p$facet, "FacetWrap"))
})

test_that("plot_trajectories() rejects unknown columns", {
  skip_if_not_installed("ggplot2")
  d <- data.frame(id = 1, t = 1, y = 1)
  expect_error(
    plot_trajectories(d, id = "id", time = "t", outcome = "missing"),
    "not found in 'data'"
  )
  expect_error(
    plot_trajectories(d, id = "id", time = "missing", outcome = "y"),
    "not found in 'data'"
  )
})

test_that("plot_trajectories() ids subset is enforced", {
  skip_if_not_installed("ggplot2")
  withr::local_seed(113)
  d <- data.frame(
    id = rep(1:3, each = 4),
    t  = rep(1:4, 3),
    y  = rnorm(12)
  )
  p <- plot_trajectories(d, id = "id", time = "t", outcome = "y", ids = c(1, 3))
  used <- unique(p$data$id)
  expect_setequal(used, c(1, 3))
  expect_error(
    plot_trajectories(d, id = "id", time = "t", outcome = "y", ids = c(1, 99)),
    "not present in the data"
  )
})

test_that(
  "plot_trajectories() complains when more than one subset arg is supplied",
  {
    skip_if_not_installed("ggplot2")
    d <- data.frame(id = rep(1:5, each = 2), t = rep(1:2, 5), y = 1:10)
    expect_error(
      plot_trajectories(d,
        id = "id", time = "t", outcome = "y",
        ids = 1:2, n_random = 3
      ),
      "at most one"
    )
  }
)

test_that(
  "plot_trajectories() pct_random accepts proportions and percentages",
  {
    skip_if_not_installed("ggplot2")
    d <- data.frame(id = rep(1:10, each = 2), t = rep(1:2, 10), y = 1:20)
    withr::local_seed(113)
    p1 <- plot_trajectories(d,
      id = "id", time = "t", outcome = "y",
      pct_random = 0.5
    )
    withr::local_seed(113)
    p2 <- plot_trajectories(d,
      id = "id", time = "t", outcome = "y",
      pct_random = 50
    )
    expect_equal(nrow(p1$data), nrow(p2$data))
  }
)

test_that(
  base::paste0(
    "plot_trajectories() seed makes the n_random draw reproducible and ",
    "leaves the RNG state alone"
  ),
  {
    skip_if_not_installed("ggplot2")
    d <- data.frame(id = rep(1:10, each = 2), t = rep(1:2, 10), y = 1:20)
    withr::local_seed(1)
    before <- get(".Random.seed", envir = globalenv())
    p1 <- plot_trajectories(d,
      id = "id", time = "t", outcome = "y",
      n_random = 3, seed = 113
    )
    # The seed is local to the call: the caller's generator state is restored.
    expect_identical(get(".Random.seed", envir = globalenv()), before)
    p2 <- plot_trajectories(d,
      id = "id", time = "t", outcome = "y",
      n_random = 3, seed = 113
    )
    expect_identical(sort(unique(p1$data$id)), sort(unique(p2$data$id)))
    expect_length(unique(p1$data$id), 3L)
  }
)

test_that("a sampled numeric subject is present even when it is the only ID", {
  d <- data.frame(id = 27, t = 1:3, y = c(3, 2, 1))
  for (p in list(
    plot_trajectories(d, "id", "t", "y", n_random = 1L, seed = 113),
    plot_trajectories(d, "id", "t", "y", pct_random = 50, seed = 113)
  )) {
    expect_identical(unname(p$data$id), d$id)
  }
  expect_error(plot_trajectories(d, "id", "t", "y", n_random = 0.5),
    class = "dmar_count_invalid"
  )
  expect_error(plot_trajectories(d, "id", "t", "y", pct_random = NA_real_),
    class = "dmar_argument_invalid"
  )
})

test_that("a seed for a deterministic plot is validated without a draw", {
  withr::local_seed(113)
  d <- data.frame(id = 1L, t = 1:3, y = c(3, 2, 1))
  before <- get(".Random.seed", envir = globalenv())
  plot_trajectories(d, "id", "t", "y", seed = 19L)
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  expect_error(plot_trajectories(d, "id", "t", "y", seed = TRUE),
    class = "dmar_argument_invalid"
  )
})
