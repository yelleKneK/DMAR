# Shrout & Fleiss (1979) Table 1 ratings
sf_data <- matrix(
  c(
    9, 2, 5, 8,
    6, 1, 3, 2,
    8, 4, 6, 8,
    7, 1, 2, 6,
    10, 5, 6, 9,
    6, 2, 4, 7
  ),
  nrow = 6, byrow = TRUE
)

test_that("icc() reproduces Shrout & Fleiss (1979) Table 2 point estimates", {
  res <- icc(sf_data, type = "all")
  # S&F report values to 2 decimal places.
  v <- function(t) round(res[["value"]][res[["type"]] == t], 2)
  expect_equal(v("ICC(1,1)"), 0.17)
  expect_equal(v("ICC(2,1)"), 0.29)
  expect_equal(v("ICC(3,1)"), 0.71)
  expect_equal(v("ICC(1,k)"), 0.44)
  expect_equal(v("ICC(2,k)"), 0.62)
  expect_equal(v("ICC(3,k)"), 0.91)
})

test_that(
  "icc() reproduces Shrout & Fleiss (1979) Table 3 confidence intervals",
  {
    res <- icc(sf_data, type = "all")
    # S&F report intervals to 2 decimal places. Round and compare exactly.
    rounded <- function(r) {
      c(
        round(read_test_field(r, "ci_lower"), 2),
        round(read_test_field(r, "ci_upper"), 2)
      )
    }

    expect_equal(rounded(res[res$type == "ICC(1,1)", ]), c(-0.13, 0.72))
    expect_equal(rounded(res[res$type == "ICC(2,1)", ]), c(0.02, 0.76))
    expect_equal(rounded(res[res$type == "ICC(3,1)", ]), c(0.34, 0.95))
  }
)

# On CRAN the file stops here, after the anchor above; the blocks below run
# in the full local suite (see cran_files in tests/testthat.R).
skip_on_cran()

test_that("icc() returns the documented columns", {
  res <- icc(sf_data, type = "ICC(2,1)")
  expect_named(res, c(
    "type", "value", "ci_lower", "ci_upper",
    "F_value", "df_1", "df_2", "p_value", "conf_level", "result_id"
  ))
  expect_equal(res$df_1, 5)
  expect_equal(res$df_2, 15)
})

test_that("icc() type aliases (1, 2, 3, 1k, 2k, 3k) all resolve correctly", {
  v_alias <- icc(sf_data, type = c("1", "2", "3", "1k", "2k", "3k"))$value
  v_full <- icc(sf_data, type = "all")$value
  # Same set of values, possibly in a different order, but order matches our
  # spec.
  expect_equal(v_alias, v_full)
})

test_that(
  "icc() average-of-k versions are functions of single-rater versions",
  {
    res <- icc(sf_data, type = "all")
    k <- ncol(sf_data)
    spear_brown <- function(rho, k) (k*rho)/(1 + (k - 1)*rho)
    for (pair in list(
      c("ICC(1,1)", "ICC(1,k)"),
      c("ICC(2,1)", "ICC(2,k)"),
      c("ICC(3,1)", "ICC(3,k)")
    )) {
      single <- res$value[res$type == pair[1]]
      average <- res$value[res$type == pair[2]]
      expect_equal(average, spear_brown(single, k), tolerance = 1e-12)
    }
  }
)

test_that("icc() rejects bad inputs", {
  expect_error(icc(sf_data, type = "ICC(7,1)"), "Unrecognized")
  expect_error(icc(matrix(1:6, nrow = 6)), "at least 2 rows.*2 columns")
  expect_error(icc(matrix(1:4, nrow = 1)), "at least 2 rows.*2 columns")
  expect_error(icc(sf_data, conf_level = 1.1), "conf_level")
  expect_error(icc("not a matrix"), "matrix")

  bad <- sf_data
  bad[1, 1] <- NA
  expect_error(icc(bad), "Missing values")
})

test_that("icc() perfect rater agreement gives ICC(3,1) = 1", {
  perfect <- matrix(rep(1:5, each = 4), nrow = 5, byrow = TRUE)
  # All raters give identical scores -> consistency ICC = 1, with the
  # warning that the error mean square is 0.
  expect_warning(res <- icc(perfect, type = "ICC(3,1)"),
    class = "dmar_error_variance_zero"
  )
  expect_equal(res$value, 1, tolerance = 1e-12)
})

test_that("icc() with type as a vector returns rows in the requested order", {
  res <- icc(sf_data, type = c("ICC(3,1)", "ICC(1,1)"))
  expect_equal(res$type, c("ICC(3,1)", "ICC(1,1)"))
})

test_that("icc() refuses SPSS user-defined missing values as it refuses NA", {
  # Treating the SPSS missing code 9 as a rating gives ICC(2,1) = .318. The
  # complete rows give .668.
  withr::local_seed(1)
  n <- 60
  t <- rnorm(n)
  r <- data.frame(
    a = round(3 + t + rnorm(n, sd = 0.5)),
    b = round(3 + t + rnorm(n, sd = 0.5)),
    c = round(3 + t + rnorm(n, sd = 0.5))
  )
  r$c[1:6] <- NA
  s <- r
  s$c <- structure(as.double(ifelse(is.na(r$c), 9, r$c)),
    labels = c(Refused = 9), na_values = 9,
    class = c(
      "haven_labelled_spss", "haven_labelled",
      "vctrs_vctr", "double"
    )
  )
  refusal <- tryCatch(icc(s), error = identity)
  expect_s3_class(refusal, "dmar_argument_invalid")
  expect_match(conditionMessage(refusal),
    "Missing values are not supported by icc()",
    fixed = TRUE
  )
  expect_match(conditionMessage(refusal), "6 in c", fixed = TRUE)
  expect_equal(icc(r[complete.cases(r), ])$value[1], 0.6684228,
    tolerance = 1e-6
  )
})

# Additive ratings: each is a subject effect plus a rater effect, so the
# two-way residual is 0. Their mean squares are those of the additive
# ratings of the AMCP package's chapter_11_table_20 (between subjects 11.1,
# between raters 46.667). Forming the residual sum of squares by
# subtraction leaves a residual mean square of rounding size and either
# sign, which can be negative and give a negative F with a p-value of 1.
icc_additive <- outer(c(4, 6, 3, 5, 8), c(3, 5, 9), "+")

test_that("icc() forms every sum of squares from its own deviations", {
  d <- .icc_decomposition(icc_additive)
  expect_equal(d$ms_R, 11.1, tolerance = 1e-12)
  expect_equal(d$ms_C, 140/3, tolerance = 1e-12)
  expect_identical(d$ms_E, 0)
  expect_true(d$zero_residual)
  expect_false(d$zero_within)
  # The mean squares agree with a two-way decomposition by lm() for
  # ratings that are not additive.
  withr::local_seed(11)
  x <- matrix(round(rnorm(40, 5, 2)), 10, 4)
  long <- data.frame(
    y = c(x), subject = factor(rep(1:10, 4)),
    rater = factor(rep(1:4, each = 10))
  )
  a <- anova(lm(y ~ subject + rater, data = long))
  d <- .icc_decomposition(x)
  expect_equal(d$ms_R, a["subject", "Mean Sq"], tolerance = 1e-12)
  expect_equal(d$ms_C, a["rater", "Mean Sq"], tolerance = 1e-12)
  expect_equal(d$ms_E, a["Residuals", "Mean Sq"], tolerance = 1e-12)
  w <- anova(lm(y ~ subject, data = long))
  expect_equal(d$ms_W, w["Residuals", "Mean Sq"], tolerance = 1e-12)
  expect_false(d$zero_residual)
})

test_that(
  base::paste0(
    "icc() returns the limiting values, with a classed warning, when the ",
    "residual mean square is 0"
  ),
  {
    w <- tryCatch(icc(icc_additive, type = "all"), warning = function(w) w)
    expect_s3_class(w, "dmar_error_variance_zero")
    expect_identical(w$types, c("ICC(2,1)", "ICC(3,1)", "ICC(2,k)", "ICC(3,k)"))
    expect_match(conditionMessage(w),
      "residual mean square of the two-way model is 0",
      fixed = TRUE
    )
    res <- suppressWarnings(icc(icc_additive, type = "all"))
    row <- function(t) res[res[["type"]] == t, ]
    # The consistency coefficients are 1 with the interval [1, 1].
    for (t in c("ICC(3,1)", "ICC(3,k)")) {
      expect_identical(
        c(row(t)$value, row(t)$ci_lower, row(t)$ci_upper),
        c(1, 1, 1)
      )
    }
    # The two-way coefficients test an infinite F with p-value 0.
    for (t in c("ICC(2,1)", "ICC(3,1)", "ICC(2,k)", "ICC(3,k)")) {
      expect_identical(row(t)$F_value, Inf)
      expect_identical(row(t)$p_value, 0)
    }
    # ICC(2,1) is ms_R / (ms_R + k ms_C / n); its limits are those of Shrout
    # and Fleiss (1979, p. 426) with the residual mean square at 0 and their
    # approximate degrees of freedom at their limit, k - 1 = 2.
    n <- 5
    k <- 3
    ms_R <- 11.1
    ms_C <- 140/3
    F_L <- qf(0.975, n - 1, k - 1)
    F_U <- qf(0.975, k - 1, n - 1)
    expect_equal(row("ICC(2,1)")$value, ms_R/(ms_R + k*ms_C/n),
      tolerance = 1e-12
    )
    expect_equal(row("ICC(2,1)")$ci_lower,
      n*ms_R/(F_L*k*ms_C + n*ms_R),
      tolerance = 1e-12
    )
    expect_equal(row("ICC(2,1)")$ci_upper,
      n*F_U*ms_R/(k*ms_C + n*F_U*ms_R),
      tolerance = 1e-12
    )
    sb <- function(r) k*r/(1 + (k - 1)*r)
    expect_equal(row("ICC(2,k)")$value, sb(row("ICC(2,1)")$value),
      tolerance = 1e-12
    )
    expect_equal(row("ICC(2,k)")$ci_lower, sb(row("ICC(2,1)")$ci_lower),
      tolerance = 1e-12
    )
    # They are the limits: ratings that are additive but for a perturbation
    # of 1e-6 give values within 1e-5 of them, with no warning.
    withr::local_seed(4)
    nudged <- icc_additive + 1e-6*matrix(rnorm(15), 5, 3)
    expect_no_warning(near <- icc(nudged, type = "all"))
    expect_true(all(is.finite(near$F_value)))
    expect_equal(near$value, res$value, tolerance = 1e-5)
    expect_equal(near$ci_lower, res$ci_lower, tolerance = 1e-5)
    expect_equal(near$ci_upper, res$ci_upper, tolerance = 1e-5)
    # The one-way coefficients rest on the within-subject mean square, which
    # is not 0, and are computed as usual.
    expect_true(is.finite(row("ICC(1,1)")$F_value))
    expect_no_warning(icc(icc_additive, type = c("ICC(1,1)", "ICC(1,k)")))
  }
)

test_that(
  base::paste0(
    "icc() treats a zero residual the same whatever the origin and units ",
    "of the ratings"
  ),
  {
    base <- suppressWarnings(icc(icc_additive, type = "all"))
    rescaled <- icc_additive*1000 + 1e6
    expect_warning(moved <- icc(rescaled, type = "all"),
      class = "dmar_error_variance_zero"
    )
    for (col in c("value", "ci_lower", "ci_upper", "F_value", "p_value")) {
      expect_equal(moved[[col]], base[[col]], tolerance = 1e-10)
    }
  }
)

test_that(
  "icc() with identical ratings from every rater gives 1 for all six types",
  {
    same <- matrix(rep(c(2, 4, 5, 7, 9), 3), 5)
    w <- tryCatch(icc(same, type = "all"), warning = function(w) w)
    expect_s3_class(w, "dmar_error_variance_zero")
    expect_length(w$types, 6L)
    res <- suppressWarnings(icc(same, type = "all"))
    expect_identical(res$value, rep(1, 6))
    expect_identical(res$ci_lower, rep(1, 6))
    expect_identical(res$ci_upper, rep(1, 6))
    expect_identical(res$F_value, rep(Inf, 6))
  }
)

test_that(
  base::paste0(
    "icc() refuses ratings with no variation among subjects, and infinite ",
    "ratings"
  ),
  {
    flat <- matrix(c(1, 2, 3, 1, 2, 3, 1, 2, 3), 3, byrow = TRUE)
    e <- tryCatch(icc(flat), error = function(e) e)
    expect_s3_class(e, "dmar_argument_invalid")
    expect_identical(e$arg, "x")
    expect_match(conditionMessage(e), "no variation among subjects",
      fixed = TRUE
    )
    expect_error(icc(matrix(5, 4, 3)), class = "dmar_argument_invalid")
    bad <- sf_data
    bad[1, 1] <- Inf
    expect_error(icc(bad), class = "dmar_argument_invalid")
  }
)
