test_that("full-width R-squared plans use simulation by default", {
  withr::local_preserve_seed()
  expect_identical(formals(ss_aipe_R2)[["method"]], "simulation")
  for (random in c(TRUE, FALSE)) {
    for (target in list(NULL, 0.80)) {
      args <- list(
        true_R2 = 0.12, p = 3L, width = 0.50, assurance = target,
        random_predictors = random, G_initial = 25L, G = 75L
      )
      set.seed(113)
      implicit <- do.call(ss_aipe_R2, args)
      following <- runif(1L)
      set.seed(113)
      explicit <- do.call(ss_aipe_R2, c(args, list(method = "simulation")))
      expect_identical(implicit, explicit)
      expect_identical(following, runif(1L))
      expect_gte(implicit[["value"]], 5L)
      expect_equal(implicit[["value"]], round(implicit[["value"]]))
      expect_null(attr(implicit, "analysis_notes", exact = TRUE))
    }
  }
})

test_that("analytical-only R-squared requests retain their public defaults", {
  withr::local_preserve_seed()
  for (args in list(
    list(true_R2 = 0.12, p = 3L, width = 0.5, which_width = "Up"),
    list(true_R2 = 0, p = 3L, width = 0.5),
    list(true_R2 = 0.12, p = 3L, width = 1)
  )) {
    set.seed(113)
    implicit <- do.call(ss_aipe_R2, args)
    following <- runif(1L)
    set.seed(113)
    expect_identical(following, runif(1L))
    explicit <- do.call(ss_aipe_R2, c(args, list(method = "analytic")))
    expect_identical(implicit, explicit)
    before <- rngtools::RNGseed()
    seeded <- do.call(ss_aipe_R2, c(args, list(seed = 411L)))
    expect_identical(seeded, explicit)
    expect_identical(rngtools::RNGseed(), before)
    expect_error(do.call(ss_aipe_R2, c(args, list(seed = 1.5))),
      class = "dmar_argument_invalid"
    )
    expect_identical(rngtools::RNGseed(), before)
    expect_error(
      do.call(ss_aipe_R2, c(args, list(method = "simulation"))),
      class = "dmar_argument_invalid"
    )
  }
})

test_that("a planner seed reproduces the search and restores the caller", {
  withr::local_seed(231L, .rng_kind = "L'Ecuyer-CMRG")
  args <- list(
    true_R2 = 0.12, p = 3L, width = 0.5, assurance = 0.8,
    G_initial = 15L, G = 35L
  )
  expected <- withr::with_seed(113L, do.call(ss_aipe_R2, args))
  seeded_args <- c(args, list(seed = 113L))
  kinds <- RNGkind()
  for (i in seq_len(2L)) {
    stats::runif(1L)
    before <- rngtools::RNGseed()
    expect_identical(do.call(ss_aipe_R2, seeded_args), expected)
    expect_identical(rngtools::RNGseed(), before)
    expect_identical(RNGkind(), kinds)
  }
  testthat::local_mocked_bindings(
    ss_aipe_R2_sensitivity = function(...) {
      stats::runif(1L)
      stop("interrupted simulation")
    },
    .package = "DMAR"
  )
  expect_error(do.call(ss_aipe_R2, seeded_args), "interrupted simulation")
  expect_identical(rngtools::RNGseed(), before)
  expect_identical(RNGkind(), kinds)
})

test_that("a planner seed restores an initially absent seed", {
  cl <- parallel::makePSOCKcluster(1L)
  withr::defer(parallel::stopCluster(cl))
  DMAR:::.dmar_init_socket_workers(cl)
  probe <- function() {
    args <- list(
      true_R2 = 0.12, p = 3L, width = 0.5, assurance = 0.8,
      G_initial = 15L, G = 35L, seed = 113L
    )
    kinds <- RNGkind()
    rngtools::RNGseed(NULL)
    do.call(DMAR::ss_aipe_R2, args)
    success <- is.null(rngtools::RNGseed()) && identical(RNGkind(), kinds)
    testthat::local_mocked_bindings(
      ss_aipe_R2_sensitivity = function(...) {
        stats::runif(1L)
        stop("interrupted simulation")
      },
      .package = "DMAR"
    )
    rngtools::RNGseed(NULL)
    err <- tryCatch(do.call(DMAR::ss_aipe_R2, args), error = identity)
    c(success, identical(conditionMessage(err), "interrupted simulation"),
      is.null(rngtools::RNGseed()), identical(RNGkind(), kinds))
  }
  environment(probe) <- baseenv()
  expect_identical(parallel::clusterCall(cl, probe)[[1L]], rep(TRUE, 4L))
})

test_that("R-squared sensitivity records how a derived size was selected", {
  args <- list(
    true_R2 = 0.2, p = 2L, width = 0.5,
    G = 20L, progress = FALSE, seed = 113L
  )
  for (method in c("analytic", "simulation")) {
    plan <- do.call(
      ss_aipe_R2_sensitivity, c(args, list(supposed_R2 = 0.2, method = method))
    )
    expect_identical(attr(plan, "planning_method"), method)
  }
  expect_error(
    do.call(
      ss_aipe_R2_sensitivity,
      c(args, list(specified_N = 30L, method = "simulation"))
    ),
    class = "dmar_argument_invalid"
  )
})
