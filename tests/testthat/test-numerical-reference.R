test_that(
  "numerical reference checks detect a lost tail and a wrong printed digit",
  {
    first_failure <- function(expr) {
      tryCatch(expr,
        expectation_failure =
          identity
      )
    }
    expect_close(c(1000, 1e-45), c(1000, 1e-45))
    expect_s3_class(
      first_failure(expect_close(0, 1e-45)),
      "expectation_failure"
    )
    expect_s3_class(
      first_failure(expect_close(c(1000, 2e-45), c(1000, 1e-45))),
      "expectation_failure"
    )
    expect_s3_class(
      first_failure(expect_close(1, matrix(1))),
      "expectation_failure"
    )
    expect_close(1e-14, 0, abs_zero = 1e-13)
    expect_printed(c(0.84, 0.125), list("0.84", c("0.12", "0.13")), 2L)
    expect_printed(0.84, "0,84", 2L, decimal_mark = ",")
    expect_failure(expect_printed(1e14 + 0.0625, "100000000000000.0", 1L))
  }
)

test_that("replication states reproduce reordered and resumed worker draws", {
  withr::local_seed(113, .rng_kind = "Mersenne-Twister")
  kind <- RNGkind()
  saved <- .Random.seed
  streams <- .dmar_replication_streams(5L, 87L)
  draw <- function(stream) {
    .dmar_local_stream(stream)
    stats::rnorm(3L)
  }
  reference <- lapply(streams, draw)
  expect_identical(RNGkind(), kind)
  expect_identical(.Random.seed, saved)
  expect_identical(.dmar_replication_streams(5L, 87L), streams)
  expect_identical(
    lapply(streams[c(4L, 1L, 5L)], draw),
    reference[c(4L, 1L, 5L)]
  )
  expect_identical(length(unique(reference)), 5L)
  expect_identical(.dmar_replication_streams(4L, 87L), streams[1:4])
  expect_error((function() {
    .dmar_local_stream(streams[[4L]])
    stats::rnorm(2L)
    stop("replication interrupted")
  })(), "replication interrupted", fixed = TRUE)
  expect_identical(RNGkind(), kind)
  expect_identical(.Random.seed, saved)
  .dmar_replication_streams(1L)
  expect_false(identical(.Random.seed, saved))
})


test_that("replications keep their draws on socket and fork workers", {
  skip_on_cran()
  withr::local_seed(113L, .rng_kind = "Mersenne-Twister")
  state <- .Random.seed
  kind <- RNGkind()
  streams <- .dmar_replication_streams(5L, 85L)
  draw <- function(stream, local_stream) {
    local_stream(stream)
    stats::rnorm(2L)
  }
  # Only the RNG installation and draw travel to the workers.
  environment(draw) <- baseenv()
  serial <- lapply(streams, draw, local_stream = .dmar_local_stream)
  indices <- c(4L, 2L, 5L)
  on_workers <- function(workers) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl))
    .dmar_init_socket_workers(cl)
    paths <- parallel::clusterEvalQ(cl, getNamespaceInfo(
      asNamespace("DMAR"),
      "path"
    ))
    expect_identical(unlist(paths), rep(getNamespaceInfo(
      asNamespace("DMAR"),
      "path"
    ), workers))
    sockets <- parallel::parLapply(
      cl, streams[indices], draw,
      local_stream = .dmar_local_stream
    )
    expect_identical(sockets, serial[indices])
    if (.Platform$OS.type != "windows") {
      forked <- parallel::mclapply(
        streams[indices], draw,
        local_stream = .dmar_local_stream, mc.cores = workers
      )
      expect_identical(forked, serial[indices])
    }
  }
  on_workers(2L)
  on_workers(3L)
  expect_identical(RNGkind(), kind)
  expect_identical(.Random.seed, state)
})

test_that(
  base::paste0(
    "a socket worker with a different DMAR installation is identified ",
    "before fitting"
  ),
  {
    expected <- normalizePath(getNamespaceInfo(asNamespace("DMAR"), "path"))
    other <- file.path(tempdir(), "other-library", "DMAR")
    testthat::local_mocked_bindings(
      clusterCall = function(...) list(expected, other), .package = "parallel"
    )
    error <- tryCatch(.dmar_init_socket_workers(NULL), error = identity)
    expect_s3_class(error, "dmar_computation_failed")
    expect_identical(error$expected_path, expected)
    expect_identical(error$worker_paths, other)
    expect_match(conditionMessage(error), "A socket worker loaded DMAR",
      fixed = TRUE
    )
  }
)

test_that(
  base::paste0(
    "a seeded operation restores the initially absent seed and all three ",
    "RNG kinds"
  ),
  {
    # A fresh R process is needed to exercise the initially missing seed
    # without changing the test runner's hidden generator state.
    cl <- parallel::makePSOCKcluster(1L)
    withr::defer(parallel::stopCluster(cl))
    .dmar_init_socket_workers(cl)
    probe <- function() {
      context <- asNamespace("DMAR")
      profiles <- list(
        c("Mersenne-Twister", "Inversion", "Rejection"),
        c("Wichmann-Hill", "Ahrens-Dieter", "Rounding"),
        c("L'Ecuyer-CMRG", "Kinderman-Ramage", "Rejection")
      )
      stream <- context$.dmar_replication_streams(1L, 3L)[[1L]]
      restart <- function() {
        withr::local_seed(113L)
        c(stats::runif(2L), stats::rnorm(2L), sample.int(99L, 3L))
      }
      vapply(profiles, function(profile) {
        # R warns when explicitly selecting its historical Rounding sampler.
        suppressWarnings(do.call(RNGkind, as.list(profile)))
        expected <- restart()
        all(vapply(c("generate", "worker", "error"), function(operation) {
          rngtools::RNGseed(NULL)
          if (operation == "generate") {
            context$.dmar_replication_streams(3L, 113L)
          } else {
            run <- function() {
              context$.dmar_local_stream(stream)
              stats::rnorm(1L)
              if (operation == "error") stop("worker interrupted")
            }
            tryCatch(run(), error = function(e) {
              stopifnot(operation == "error", conditionMessage(
                e
              ) == "worker interrupted")
            })
          }
          is.null(rngtools::RNGseed()) && identical(RNGkind(), profile) &&
            identical(restart(), expected)
        }, logical(1L)))
      }, logical(1L))
    }
    environment(probe) <- baseenv()
    expect_identical(parallel::clusterCall(cl, probe)[[1L]], rep(TRUE, 3L))
  }
)
