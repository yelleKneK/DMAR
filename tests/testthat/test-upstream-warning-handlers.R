# Inject the warning emitted by the engine alongside a distinct diagnostic.
# A handler which suppresses all warnings or none must fail these tests.
emit_engine_warnings <- function(messages, value) {
  for (message in messages) warning(message, call. = FALSE)
  value
}

test_that(
  "the power guard rejects imprecise pnbeta results and passes other warnings",
  {
    local_mocked_bindings(.R2_change_power = function(...) {
      emit_engine_warnings(c(
        "full precision may not have been achieved in pnbeta",
        "unrelated numerical warning"
      ), 0.7)
    })
    w <- capture_warnings(power <- .R2_change_power_guarded(
      100, 0.1, 2, 1, 0.05,
      TRUE
    ))
    expect_identical(w, "unrelated numerical warning")
    expect_identical(power, NA_real_)
  }
)

test_that("resampling guards suppress only the warnings reported elsewhere", {
  fn <- function(d) {
    emit_engine_warnings(c(
      "lavaan: some pairwise combinations have zero coverage",
      "lavaan: less than 10% coverage",
      "another engine: zero coverage"
    ), 0.75)
  }
  w <- capture_warnings(.boot_replicate(fn, 1, "keep"))
  expect_identical(w, "another engine: zero coverage")
  withr::local_options(dmar.bootstrap_exploratory = TRUE)
  w <- capture_warnings(.boot_ci_endpoints_quiet(emit_engine_warnings(c(
    "extreme order statistics used as endpoints", "another boot warning"
  ), 1), TRUE))
  expect_identical(w, "another boot warning")
})

test_that(
  "OpenMx status warnings are replaced by the recorded optimizer status",
  {
    skip_if_not_installed("OpenMx")
    local_mocked_bindings(mxRun = function(...) {
      emit_engine_warnings(c(
        "Model returned a non-zero status code 5",
        "a distinct OpenMx diagnostic"
      ), 5L)
    }, .package = "OpenMx")
    w <- capture_warnings(code <- .crd_run_openmx(NULL))
    expect_identical(w, "a distinct OpenMx diagnostic")
    expect_identical(code, 5L)
  }
)

test_that("lavaan's failed robust fit indices produce one qualified warning", {
  skip_if_not_installed("lavaan")
  local_mocked_bindings(summary = function(...) {
    emit_engine_warnings(c(
      "lavaan->lav_fit_cfi_lavobject(): NA",
      "lavaan->lav_fit_rmsea_lavobject(): NA",
      "lavaan->lav_fit_gfi_lavobject(): NA",
      "another lavaan diagnostic"
    ), TRUE)
  }, .package = "lavaan")
  w <- capture_warnings(ok <- .fa_second_order_summary(NULL, FALSE))
  expect_identical(ok, TRUE)
  expect_length(w, 2L)
  expect_identical(w[[1L]], "another lavaan diagnostic")
  expect_match(w[[2L]], "robust CFI, TLI, RMSEA, and GFI", fixed = TRUE)
})

test_that("regression fits pass a different lavaan warning through", {
  skip_if_not_installed("lavaan")
  original <- lavaan::sem
  local_mocked_bindings(sem = function(...) {
    emit_engine_warnings(c(
      "some observed variances are a factor 1000 times larger",
      "a different variance warning"
    ), original(...))
  }, .package = "lavaan")
  w <- capture_warnings(mlmr(mpg ~ wt,
    data = mtcars, ci_method = "wald",
    effect_sizes = FALSE
  ))
  expect_identical(w, "a different variance warning")
  w <- capture_warnings(mlmr_mv(cbind(mpg, disp) ~ wt,
    data = mtcars,
    ci_method = "wald", effect_sizes = FALSE
  ))
  expect_identical(w, "a different variance warning")
})

test_that(
  "the regression bootstrap reports its own count and passes other warnings",
  {
    skip_if_not_installed("lavaan")
    local_mocked_bindings(lavBootstrap = function(...) {
      emit_engine_warnings(c(
        "1 bootstrap run failed or did not converge",
        "a different bootstrap warning"
      ), matrix(1:400))
    }, .package = "lavaan")
    w <- capture_warnings(.mlmr_boot_ci(
      NULL, list(), "b", 0.95, 400,
      "ordinary"
    ))
    expect_identical(w, "a different bootstrap warning")
  }
)

test_that(
  "lavaan fit indices pass a warning outside the noncentral chi-square guard",
  {
    skip_if_not_installed("lavaan")
    fit <- lavaan::cfa("visual =~ x1 + x2 + x3 + x4",
      data = lavaan::HolzingerSwineford1939
    )
    original <- lavaan::fitMeasures
    local_mocked_bindings(fitMeasures = function(...) {
      emit_engine_warnings(c(
        "pnchisq(x=1, ..): not converged",
        "a different fit measure warning"
      ), original(...))
    }, .package = "lavaan")
    w <- capture_warnings(sem_fit_measures(fit))
    expect_true("a different fit measure warning" %in% w)
    expect_false(any(grepl("pnchisq", w, fixed = TRUE)))
  }
)

test_that("HTMT passes an unrelated correlation warning through", {
  original <- stats::cor
  local_mocked_bindings(cor = function(...) {
    emit_engine_warnings(c(
      "the standard deviation is zero",
      "a different correlation warning"
    ), original(...))
  }, .package = "stats")
  d <- mtcars[c("mpg", "disp", "hp", "wt")]
  w <- capture_warnings(htmt(d, list(A = c("mpg", "disp"), B = c("hp", "wt"))))
  expect_identical(w, "a different correlation warning")
})

test_that("the R-squared planning guard recognizes just its undefined bound", {
  local_mocked_bindings(ci_R2 = function(...) {
    emit_engine_warnings(
      c(
        base::paste0(
          "at a population squared multiple correlation of 0 the ",
          "probability is small"
        ),
        "another squared correlation warning"
      ),
      data.frame(
        term = "ci_upper", value = NA_real_,
        prob_less = NA_real_, prob_greater = NA_real_
      )
    )
  })
  w <- capture_warnings(bound <- .ci_R2_planning(conf_level = 0.9))
  expect_identical(w, "another squared correlation warning")
  expect_identical(bound$value, 0)
  expect_equal(bound$prob_greater, 0.05)
})

test_that(
  "imputation passes diagnostics outside its three logged-warning forms",
  {
    skip_if_not_installed("mice")
    original <- mice::mice
    local_mocked_bindings(mice = function(...) {
      emit_engine_warnings(c(
        "Number of logged events: 1", "partial match of foo",
        "partial argument match of foo",
        "a different imputation warning"
      ), original(...))
    }, .package = "mice")
    withr::local_seed(113)
    d <- as.data.frame(matrix(sample.int(5, 400, replace = TRUE), 100, 4))
    d[seq(5, 100, 5), 2L] <- NA
    w <- capture_warnings(.mi_complete(d, names(d),
      impute = "pmm", m = 1L,
      maxit = 1L
    ))
    expect_identical(w, "a different imputation warning")
  }
)
