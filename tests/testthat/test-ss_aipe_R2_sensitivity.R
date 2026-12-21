## The per-replication file uses ci_width_lower, ci_width_upper and ci_width.
## Its output rows summarize the corresponding columns.

test_that(
  "the per-replication widths carry the names of the rows that summarize them",
  {
    skip_on_cran()
    path <- tempfile(fileext = ".csv")
    on.exit(unlink(path))
    res <- suppressMessages(ss_aipe_R2_sensitivity(
      true_R2 = 0.3, specified_N = 60, width = 0.3, p = 2, G = 40,
      progress = FALSE, filename = path, seed = 113
    ))
    f <- utils::read.csv(path)
    expect_named(f, c(
      "ci_lower", "R2", "ci_upper", "ci_width_lower",
      "ci_width_upper", "ci_width"
    ))
    v <- stats::setNames(res$value, res$term)
    for (col in c("ci_width_lower", "ci_width_upper", "ci_width")) {
      expect_equal(v[[paste0("mean_", col)]], mean(f[[col]], na.rm = TRUE))
      expect_equal(v[[paste0("median_", col)]], median(f[[col]], na.rm = TRUE))
      expect_equal(v[[paste0("sd_", col)]], sd(f[[col]], na.rm = TRUE))
    }
    # The widths are the distances from the observed R2 to each limit.
    expect_equal(f$ci_width_lower, f$R2 - f$ci_lower)
    expect_equal(f$ci_width_upper, f$ci_upper - f$R2)
    expect_equal(f$ci_width, f$ci_upper - f$ci_lower)
    expect_false(any(c(
      "lower_width_ci", "upper_width_ci",
      "width_ci"
    ) %in% names(
      f
    )))
  }
)

test_that("true_R2, width, or p left out is refused by name", {
  skip_on_cran()
  # Each is needed whether the sample size is planned from supposed_R2 or
  # given as specified_N, so a call without it is refused in its own name
  # before anything is planned or simulated.
  refused <- function(expr, arg) {
    e <- tryCatch(expr, error = function(e) e)
    expect_s3_class(e, "dmar_argument_invalid")
    expect_s3_class(e, "dmar_refusal")
    expect_identical(e$arg, arg)
    expect_match(conditionMessage(e), sprintf("You need to specify '%s'", arg),
      fixed = TRUE
    )
  }
  refused(ss_aipe_R2_sensitivity(
    true_R2 = 0.5, supposed_R2 = 0.5, p = 5,
    G = 5, progress = FALSE
  ), "width")
  refused(ss_aipe_R2_sensitivity(
    true_R2 = 0.5, specified_N = 100, p = 5,
    G = 5, progress = FALSE
  ), "width")
  refused(ss_aipe_R2_sensitivity(
    supposed_R2 = 0.5, width = 0.1, p = 5,
    G = 5, progress = FALSE
  ), "true_R2")
  refused(ss_aipe_R2_sensitivity(
    specified_N = 100, width = 0.1, p = 5,
    G = 5, progress = FALSE
  ), "true_R2")
  refused(ss_aipe_R2_sensitivity(
    true_R2 = 0.5, specified_N = 100, width = 0.1,
    G = 5, progress = FALSE
  ), "p")
  refused(ss_aipe_R2_sensitivity(
    true_R2 = 0.5, supposed_R2 = 0.5, width = 0.1,
    G = 5, progress = FALSE
  ), "p")
})

test_that(
  "a width that is not positive or not below 1 is refused in the name of width",
  {
    for (w in c(0, -0.1, 1, 1.5)) {
      e <- tryCatch(
        ss_aipe_R2_sensitivity(
          true_R2 = 0.5, supposed_R2 = 0.5,
          width = w, p = 5, G = 5,
          progress = FALSE
        ),
        error = function(e) e
      )
      expect_s3_class(e, "dmar_argument_invalid")
      expect_identical(e$arg, "width")
      expect_identical(e$value, w)
    }
  }
)

test_that("the saved R-squared replications reproduce every interval summary", {
  path <- tempfile(fileext = ".csv")
  withr::defer(unlink(path))
  truth <- 0.01
  width <- 0.3
  for (random in c(FALSE, TRUE)) {
    fit <- suppressMessages(ss_aipe_R2_sensitivity(
      true_R2 = truth, specified_N = 20L, width = width, p = 2L,
      conf_level = 0.8, random_predictors = random,
      generate_random_predictors = random, G = 100L, seed = 113L,
      progress = FALSE, filename = path
    ))
    raw <- utils::read.csv(path)
    usable <- is.finite(raw[["ci_lower"]]) & is.finite(raw[["ci_upper"]])
    intervals <- raw[usable, , drop = FALSE]
    counts <- attr(fit, "simulation", exact = TRUE)
    expect_identical(counts[["attempted"]], nrow(raw))
    expect_identical(counts[["returned"]], nrow(intervals))
    expect_identical(counts[["failed"]], sum(!usable))
    expect_gt(counts[["failed"]], 0L)
    expect_gt(sum(!usable & is.finite(raw[["ci_lower"]])), 0L)

    measured <- stats::setNames(fit[["value"]], fit[["term"]])
    columns <- c(
      "ci_lower", "ci_upper", "ci_width_lower", "ci_width_upper", "ci_width"
    )
    for (name in columns) {
      values <- intervals[[name]]
      expect_equal(measured[[paste0("mean_", name)]], mean(values))
      expect_equal(measured[[paste0("median_", name)]], median(values))
      expect_equal(measured[[paste0("sd_", name)]], stats::sd(values))
    }
    expect_equal(measured[["mean_R2"]], mean(raw[["R2"]]))
    expect_equal(measured[["median_R2"]], median(raw[["R2"]]))
    expect_equal(measured[["sd_R2"]], stats::sd(raw[["R2"]]))

    misses_low <- intervals[["ci_lower"]] > truth
    misses_high <- intervals[["ci_upper"]] < truth
    met_width <- intervals[["ci_width"]] <= width
    expect_equal(measured[["pct_ci_miss_low"]], mean(misses_low))
    expect_equal(measured[["pct_ci_miss_high"]], mean(misses_high))
    expect_equal(
      measured[["total_type_I_error"]],
      mean(misses_low | misses_high)
    )
    expect_equal(measured[["pct_ci_less_width"]], mean(met_width))
    expect_equal(counts[["width_target_probability"]], mean(met_width))
  }
})

test_that(
  "unavailable intervals and an endpoint equal to R-squared count separately",
  {
    limits <- rbind(c(0.25, 0.4), c(0.1, 0.25), c(0.3, 0.5), c(0, NA))
    index <- 0L
    local_mocked_bindings(ci_R2 = function(R2, ...) {
      index <<- index + 1L
      data.frame(
        term = c("ci_lower", "R2", "ci_upper"),
        value = c(limits[index, 1L], R2, limits[index, 2L])
      )
    })
    run <- function(G) {
      ss_aipe_R2_sensitivity(
        true_R2 = 0.25, specified_N = 20L, width = 0.4,
        p = 2L, G = G, seed = 113L, progress = FALSE
      )
    }
    fit <- run(4L)
    v <- stats::setNames(fit[["value"]], fit[["term"]])
    expect_equal(v[["pct_ci_miss_low"]], 1/3)
    expect_identical(v[["pct_ci_miss_high"]], 0)
    expect_equal(v[["total_type_I_error"]], 1/3)
    expect_identical(attr(fit, "simulation")[["failed"]], 1L)
  }
)

test_that("an R-squared run with one unreturned interval reports no coverage", {
  withr::local_seed(113L,
    .rng_kind = "Mersenne-Twister",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection"
  )
  # The simulated F falls below the central lower-tail cutoff at this seed.
  empty <- ss_aipe_R2_sensitivity(
    true_R2 = 0.01, specified_N = 8L, width = 0.3, p = 1L,
    conf_level = 0.8, random_predictors = FALSE,
    generate_random_predictors = FALSE, G = 1L, seed = 113L, progress = FALSE
  )
  v <- stats::setNames(empty[["value"]], empty[["term"]])
  conditional <- grepl(
    "^(mean|median|sd)_ci_|^pct_ci_|^total_type_I_error$",
    names(v)
  )
  expect_identical(unname(v[conditional]), rep(NA_real_, sum(conditional)))
  expect_true(is.finite(v[["mean_R2"]]))
  record <- attr(empty, "simulation")
  expect_identical(record[["attempted"]], 1L)
  expect_identical(record[["returned"]], 0L)
  expect_identical(record[["failed"]], 1L)
})
