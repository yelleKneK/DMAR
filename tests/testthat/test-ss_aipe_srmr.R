.srmr_plan_design <- function() {
  S <- matrix(c(1, 0.35, 0.10, 0.35, 2, -0.15, 0.10, -0.15, 1.6), 3, 3,
    dimnames = list(letters[1:3], letters[1:3])
  )
  model <- c(
    "a ~~ a", "b ~~ b", "c ~~ c",
    "a ~~ 0*b", "a ~~ 0*c", "b ~~ 0*c"
  )
  list(S = S, model = model)
}

test_that(
  "SRMR planning replays study fits and covers the population projection",
  {
    skip_if_not_installed("lavaan")
    d <- .srmr_plan_design()
    R <- stats::cov2cor(d$S)
    target <- sqrt(sum(R[lower.tri(R)]^2)/6)
    for (family in c("normal", "t")) {
      N <- c(60L, 160L)
      set.seed(56)
      before <- .Random.seed
      r <- ss_aipe_srmr(d$model, d$S, 0.13, N,
        assurance = 0.75,
        distribution = family, G = 4L, seed = 12
      )
      expect_identical(.Random.seed, before)
      expect_equal(r$population_srmr, rep(target, 2), tolerance = 1e-6)
      expect_equal(r$attempted, c(4L, 4L))
      set.seed(12)
      got <- list()
      for (n in N) for (i in 1:4) {
        z <- matrix(stats::rnorm(n*3L), n, 3) %*% chol(d$S)
        if (family == "t") z <- z*sqrt(6/stats::rchisq(n, 8))
        f <- lavaan::sem(d$model,
          data = as.data.frame(z), fixed.x = FALSE,
          meanstructure = TRUE,
          estimator = if (family == "t") "MLR" else "ML"
        )
        tab <- sem_residual_fit(f)
        got[[length(got) + 1L]] <- tab$value[match(c(
          "unbiased_srmr_ci_lower",
          "unbiased_srmr_ci_upper"
        ), tab$term)]
      }
      ref <- do.call(rbind, got)
      trials <- attr(r, "studies")
      expect_equal(trials$ci_lower, ref[, 1])
      expect_equal(trials$ci_upper, ref[, 2])
      narrow <- tapply(ref[, 2] - ref[, 1] <= 0.13, trials$N, mean)
      coverage <- tapply(
        ref[, 1] <= target & target <= ref[, 2], trials$N,
        mean
      )
      expect_equal(r$width_assurance, as.numeric(narrow))
      expect_equal(r$coverage, as.numeric(coverage))
      expect_equal(r$mean_width, as.numeric(tapply(
        ref[, 2] - ref[, 1],
        trials$N, mean
      )))
      expect_identical(attr(r, "selected_N"), if (any(narrow >= 0.75)) min(N[
        narrow >= 0.75
      ]) else NA_integer_)
      v <- ss_aipe_srmr_sensitivity(r, specified_N = 200L, G = 2L, seed = 27L)
      expect_equal(v$population_srmr, target, tolerance = 1e-6)
      expect_identical(v$N, 200L)
      expect_identical(attr(v, "design")$estimator, attr(r, "design")$estimator)
      if (family == "normal") {
        miss <- ss_aipe_srmr_sensitivity(r,
          distribution = "t", specified_N = 100L,
          G = 2L, seed = 27
        )
        robust <- ss_aipe_srmr_sensitivity(r,
          distribution = "t", estimator = "MLR",
          specified_N = 100L, G = 2L, seed = 27
        )
        expect_identical(attr(miss, "design")$estimator, "ML")
        expect_identical(attr(robust, "design")$estimator, "MLR")
        expect_false(identical(miss$mean_width, robust$mean_width))
      }
      expect_identical(attr(v, "planned_N"), attr(r, "selected_N"))
    }
  }
)

test_that("failed and unavailable intervals count against width assurance", {
  skip_if_not_installed("lavaan")
  d <- .srmr_plan_design()
  env <- new.env()
  env$i <- 0L
  local_mocked_bindings(sem_residual_fit = function(...) {
    env$i <- env$i + 1L
    if (env$i == 2L) stop("test fit failed")
    data.frame(
      term = c(
        "unbiased_srmr", "unbiased_srmr_ci_lower",
        "unbiased_srmr_ci_upper"
      ),
      value = if (env$i == 3L) c(NA, NA, NA) else c(0.1, 0, 0.20)
    )
  })
  x <- ss_aipe_srmr(d$model, d$S, 0.3, 100L, assurance = 0.8, G = 4L, seed = 2)
  expect_identical(attr(x, "studies")$status, c(
    "usable", "failed", "undefined",
    "usable"
  ))
  expect_equal(x$coverage, 1)
  expect_equal(x$unconditional_coverage, 0.5)
  expect_equal(x$width_assurance, 0.5)
  expect_equal(x$mean_width, 0.20)
  expect_identical(attr(x, "selected_N"), NA_integer_)
  expect_error(ss_aipe_srmr_sensitivity(x), class = "dmar_argument_invalid")
})

test_that(
  "SRMR planning refuses unsupported populations and cancels with counts",
  {
    skip_if_not_installed("lavaan")
    d <- .srmr_plan_design()
    expect_error(
      ss_aipe_srmr(d$model, d$S, 0.1, 100,
        distribution = "t",
        df_t = 4
      ),
      class = "dmar_argument_invalid"
    )
    bad <- d$S
    bad[1, 2] <- bad[2, 1] <- 10
    expect_error(ss_aipe_srmr(d$model, bad, 0.1, 100),
      class = "dmar_argument_invalid"
    )
    expect_error(ss_aipe_srmr(d$model, d$S, 0.1, 2),
      class = "dmar_argument_invalid"
    )
    expect_error(ss_aipe_srmr(
      c("a ~~ a + b + c", "b ~~ b + c", "c ~~ c"), d$S, 0.1,
      100
    ), class = "dmar_argument_invalid")
    e <- tryCatch(
      ss_aipe_srmr(d$model, d$S, 0.1, 100,
        G = 4, seed = 33,
        progress = function(done, total) done < 2
      ),
      error = identity
    )
    expect_s3_class(e, "dmar_bootstrap_cancelled")
    expect_equal(e$done, 2)
    fresh <- ss_aipe_srmr(d$model, d$S, 0.1, 100, G = 4, seed = 33)
    expect_equal(fresh$attempted, 4)
  }
)
