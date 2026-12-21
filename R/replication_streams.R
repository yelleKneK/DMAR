# A socket process starts with a fresh library search path. Load this
# exact DMAR before sending any closures that refer to its namespace.
.dmar_init_socket_workers <- function(cl) {
  package_path <- normalizePath(getNamespaceInfo(asNamespace("DMAR"), "path"))
  installed <- file.exists(file.path(package_path, "Meta", "package.rds"))
  initialize <- function(package_path, libraries, installed) {
    if (installed) libraries <- c(dirname(package_path), libraries)
    .libPaths(libraries)
    if (installed) {
      loadNamespace("DMAR", lib.loc = dirname(package_path))
    } else {
      pkgload::load_all(package_path,
        attach = FALSE, export_all = FALSE,
        helpers = FALSE, attach_testthat = FALSE, quiet = TRUE
      )
    }
    normalizePath(getNamespaceInfo(asNamespace("DMAR"), "path"))
  }
  # Serializing a closure from DMAR's namespace could load a different
  # installation on the worker before its library path has been set.
  environment(initialize) <- baseenv()
  paths <- unlist(
    parallel::clusterCall(
      cl, initialize, package_path,
      .libPaths(), installed
    ),
    use.names = FALSE
  )
  if (any(paths != package_path)) {
    other <- unique(paths[paths != package_path])
    .dmar_refuse(
      c(
        "A socket worker loaded DMAR from ", paste(other, collapse = ", "),
        ". This R session loaded DMAR from ", package_path,
        ". Check which DMAR installation the workers load at startup."
      ),
      "computation_failed",
      expected_path = package_path, worker_paths = other
    )
  }
  invisible(NULL)
}

# When there is no .Random.seed, R still retains three generator settings.
# Give withr a temporary seed under those settings to restore at scope exit,
# then remove that seed to restore the caller's originally uninitialized state.
.dmar_preserve_absent_rng <- function(envir = parent.frame()) {
  if (is.null(rngtools::RNGseed())) {
    withr::local_preserve_seed(.local_envir = envir)
    invisible(stats::runif(1L))
  }
}

# A fixed scalar seed picks one independent L'Ecuyer-CMRG stream per
# replication. Without a supplied seed the caller's generator advances once.
.dmar_replication_streams <- function(n, seed = NULL) {
  .dmar_check_seed(seed)
  if (is.null(seed)) seed <- sample.int(.Machine[["integer.max"]], 1L)
  .dmar_preserve_absent_rng()
  withr::local_seed(
    seed,
    .rng_kind = "L'Ecuyer-CMRG", .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )
  streams <- vector("list", n)
  streams[[1L]] <- rngtools::RNGseed()
  for (i in seq_len(n - 1L)) {
    streams[[i + 1L]] <- parallel::nextRNGStream(streams[[i]])
  }
  streams
}

# Install the complete state for just this task, including its generator kinds.
.dmar_local_stream <- function(stream, envir = parent.frame()) {
  .dmar_preserve_absent_rng(envir)
  withr::local_preserve_seed(.local_envir = envir)
  rngtools::RNGseed(stream)
  invisible(NULL)
}
