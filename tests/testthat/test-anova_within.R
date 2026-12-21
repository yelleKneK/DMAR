# Built-in within-subjects example used throughout these tests.
get_orthodont <- function() {
  skip_if_not_installed("nlme")
  nlme::Orthodont
}

test_that("anova_within() reproduces base R aov(... + Error()) on Orthodont", {
  ortho <- get_orthodont()
  res <- anova_within(ortho, id = "Subject", time = "age", outcome = "distance")

  ortho2 <- ortho
  ortho2$age_f <- factor(ortho2$age)
  fit <- aov(distance ~ age_f + Error(Subject/age_f), data = ortho2)
  ref <- summary(fit)[["Error: Subject:age_f"]][[1]]

  none_row <- res[res$adjustment == "none", ]
  expect_equal(none_row$F_value, ref[["F value"]][1], tolerance = 1e-6)
  expect_equal(none_row$df_1, ref[["Df"]][1])
  expect_equal(none_row$df_2, ref[["Df"]][2])
  expect_close(none_row$p_value, ref[["Pr(>F)"]][1], rel = 1e-12)
})

test_that(
  base::paste0(
    "anova_within() partial eta squared matches SS_effect / (SS_effect + ",
    "SS_error)"
  ),
  {
    withr::local_seed(113)
    n <- 25
    k <- 4
    Y <- matrix(rnorm(n*k), nrow = n) + matrix(rep(c(0, 0.5, 1, 1.5), each = n),
      nrow = n
    )
    res <- anova_within(Y)
    none <- res[res$adjustment == "none", ]
    ss_eff <- (none$F_value*none$df_1/none$df_2)/(1 + none$F_value*none$df_1/
                                                    none$df_2)
    expect_equal(attr(res, "eta_squared_partial"), unname(ss_eff),
      tolerance = 1e-12
    )
  }
)

test_that(
  "anova_within() epsilon-adjusted df scale linearly with the unadjusted df",
  {
    ortho <- get_orthodont()
    res <- anova_within(ortho,
      id = "Subject", time = "age",
      outcome = "distance"
    )
    none <- res[res$adjustment == "none", ]
    for (adj in c("Greenhouse-Geisser", "Huynh-Feldt", "lower_bound")) {
      row <- res[res$adjustment == adj, ]
      expect_equal(row$df_1, none$df_1*row$epsilon, tolerance = 1e-12)
      expect_equal(row$df_2, none$df_2*row$epsilon, tolerance = 1e-12)
    }
  }
)

test_that("anova_within() attaches the Mauchly test result as an attribute", {
  withr::local_seed(113)
  Y <- matrix(rnorm(20*4), nrow = 20)
  res <- anova_within(Y)
  m <- attr(res, "mauchly")
  expect_s3_class(m, "data.frame")
  expect_equal(m$n_subjects, 20)
  expect_equal(m$n_levels, 4)
})

test_that("anova_within() rejects bad inputs", {
  expect_error(
    anova_within(matrix(1, nrow = 1, ncol = 4)),
    "At least 2 subjects"
  )
  expect_error(
    anova_within(matrix(1:4, nrow = 4, ncol = 1)),
    "At least 2 within-subjects levels"
  )
  bad <- matrix(c(1, NA), nrow = 2, ncol = 2)
  expect_error(anova_within(bad), "Missing")
})

test_that("long-format input gives the same result as wide-format", {
  ortho <- get_orthodont()
  long_res <- anova_within(ortho,
    id = "Subject",
    time = "age", outcome = "distance"
  )
  Y <- stats::reshape(ortho,
    timevar = "age", idvar = "Subject",
    direction = "wide"
  )
  Y <- as.matrix(Y[, grep("distance", names(Y))])
  storage.mode(Y) <- "double"
  wide_res <- anova_within(Y)
  expect_equal(long_res$F_value, wide_res$F_value, tolerance = 1e-12)
  expect_close(long_res$p_value, wide_res$p_value, rel = 1e-12)
})

test_that(
  "anova_within() forms the residual sum of squares from the residuals",
  {
    # Additive scores: each is a subject effect plus a condition effect.
    # The total less the other two sums of squares leaves a residual of
    # rounding size and either sign, which can give a large negative F with a
    # p-value of 1; the residuals themselves give a residual of 0.
    additive <- outer(c(2, 4, 5, 7, 9), c(0, 1, 3), "+")
    res <- suppressWarnings(anova_within(additive))
    expect_true(all(res$F_value > 0))
    expect_identical(res$p_value[res$adjustment == "none"], 0)
    # For scores that are not additive the F agrees with aov().
    withr::local_seed(8)
    Y <- matrix(round(rnorm(40, 10, 2)), 10, 4)
    long <- data.frame(
      y = c(Y), subject = factor(rep(1:10, 4)),
      time = factor(rep(1:4, each = 10))
    )
    a <- summary(aov(y ~ time + Error(subject/time), data = long))
    tab <- a[["Error: subject:time"]][[1]]
    F_aov <- tab[grepl("^time", rownames(tab)), "F value"]
    expect_equal(anova_within(Y)$F_value[1L], F_aov, tolerance = 1e-10)
  }
)

test_that(
  base::paste0(
    "scores with no error variation give limiting values and NA sphericity ",
    "estimates"
  ),
  {
    # Additive scores: the contrast covariance matrix is 0, so W and the
    # Greenhouse-Geisser and Huynh-Feldt epsilons are 0/0. Computed from the
    # rounding error in that matrix, they take values that differ from one
    # platform to another.
    additive <- outer(c(2, 4, 5, 7, 9), c(0, 1, 3), "+")
    w <- tryCatch(anova_within(additive), warning = function(w) w)
    expect_s3_class(w, "dmar_error_variance_zero")
    expect_match(conditionMessage(w), "^anova_within\\(\\)")
    # One warning, not one from each of the functions anova_within() calls.
    seen <- new.env()
    seen$n <- 0L
    res <- withCallingHandlers(anova_within(additive), warning = function(w) {
      seen$n <- seen$n + 1L
      invokeRestart("muffleWarning")
    })
    expect_identical(seen$n, 1L)
    row <- function(a) res[res[["adjustment"]] == a, ]
    expect_identical(res$F_value, rep(Inf, 4))
    expect_identical(row("none")$p_value, 0)
    expect_identical(row("lower_bound")$p_value, 0)
    expect_identical(row("lower_bound")$epsilon, 0.5)
    for (a in c("Greenhouse-Geisser", "Huynh-Feldt")) {
      expect_true(is.na(row(a)$epsilon))
      expect_true(is.na(row(a)$p_value))
    }
    expect_identical(attr(res, "eta_squared_partial"), 1)
    expect_true(is.na(attr(res, "mauchly")$W))
    # The sphericity functions on their own.
    expect_warning(m <- mauchly_test(additive),
      class = "dmar_error_variance_zero"
    )
    expect_true(is.na(m$W) && is.na(m$p_value))
    expect_warning(e <- epsilon_corrections(additive),
      class = "dmar_error_variance_zero"
    )
    expect_true(all(is.na(e$epsilon[1:2])))
    expect_identical(e$epsilon[3], 0.5)
    # The same whatever the origin and units.
    moved <- suppressWarnings(anova_within(additive*1000 + 1e6))
    expect_identical(moved$p_value, res$p_value)
    # With two conditions every epsilon is 1.
    two <- suppressWarnings(anova_within(outer(1:5, c(0, 2), "+")))
    expect_identical(two$p_value, rep(0, 4))
    expect_identical(suppressWarnings(epsilon_corrections(
      outer(1:5, c(0, 2), "+")
    ))$epsilon, c(1, 1, 1))
    # Scores that are perturbed slightly are ordinary.
    withr::local_seed(5)
    nudged <- additive + 1e-6*matrix(rnorm(15), 5, 3)
    expect_no_warning(near <- anova_within(nudged))
    expect_true(all(is.finite(near$F_value)))
  }
)

test_that("anova_within() refuses scores with no variation within subjects", {
  e <- tryCatch(anova_within(matrix(rep(1:5, 3), 5)), error = function(e) e)
  expect_s3_class(e, "dmar_argument_invalid")
  expect_identical(e$arg, "x")
})
