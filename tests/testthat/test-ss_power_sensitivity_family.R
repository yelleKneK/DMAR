## Monte Carlo sensitivity-analysis tests for the ss_power_* family. These
## are inherently slow; gated by skip_on_cran() to keep the CRAN test budget
## in check. The closed-form planners (test-ss_power_R2.R,
## test-ss_power_reg_coef.R) cover the same functional surface that runs on
## CRAN.

test_that(
  "ss_power_R2_sensitivity() returns a tidy data.frame with the expected rows",
  {
    skip_on_cran()
    withr::local_seed(113)
    res <- suppressMessages(
      ss_power_R2_sensitivity(
        true_R2 = 0.30, supposed_R2 = 0.30,
        desired_power = 0.80, p = 5,
        random_predictors = TRUE, G = 100,
        progress = FALSE
      )
    )
    expect_s3_class(res, "data.frame")
    expect_named(res, c("term", "value", "result_id"))
    expect_true(all(c(
      "total_N", "empirical_power", "analytic_power",
      "mean_R2", "F_crit"
    ) %in% res$term))
    # The planning inputs are echoed under their own names.
    v <- stats::setNames(res$value, res$term)
    expect_equal(unname(v["true_R2"]), 0.30)
    expect_equal(unname(v["supposed_R2"]), 0.30)
    expect_equal(unname(v["p"]), 5)
    expect_equal(unname(v["desired_power"]), 0.80)
    expect_equal(unname(v["alpha_level"]), 0.05)
    # Empirical power should be within a generous MC tolerance of the analytic
    # power (G = 100, SE ~ 0.04 at power 0.8).
    emp <- res$value[res$term == "empirical_power"]
    ana <- res$value[res$term == "analytic_power"]
    expect_lt(abs(emp - ana), 0.15)
  }
)

test_that("ss_power_R2_sensitivity() honors specified_N", {
  skip_on_cran()
  withr::local_seed(113)
  res <- suppressMessages(
    ss_power_R2_sensitivity(
      true_R2 = 0.30, specified_N = 50,
      p = 5, G = 100, progress = FALSE
    )
  )
  expect_equal(res$value[res$term == "total_N"], 50)
  # With a directly specified size there is no planning value to echo.
  v <- stats::setNames(res$value, res$term)
  expect_true(is.na(v["supposed_R2"]))
  expect_true(is.na(v["desired_power"]))
})

test_that(
  base::paste0(
    "ss_power_R2_sensitivity() crossing fixed planning with random data ",
    "realizes lower empirical power than analytic"
  ),
  {
    skip_on_cran()
    withr::local_seed(113)
    # When planning under fixed predictors but data are random, the realized
    # power should fall short of the analytic fixed-predictor power because
    # Cohen's noncentral-F overstates random-predictor power.
    res <- suppressMessages(
      ss_power_R2_sensitivity(
        true_R2 = 0.30, supposed_R2 = 0.30,
        desired_power = 0.80, p = 5,
        random_predictors = FALSE,
        generate_random_predictors = TRUE,
        G = 1500, progress = FALSE
      )
    )
    emp <- res$value[res$term == "empirical_power"]
    ana <- res$value[res$term == "analytic_power"]
    expect_lt(emp, ana)
  }
)

test_that("ss_power_reg_coef_sensitivity() returns a tidy summary frame", {
  skip_on_cran()
  withr::local_seed(113)
  Sigma_X <- matrix(c(1, 0.3, 0.3, 1), nrow = 2)
  cov_YX <- c(0.4, 0.3)
  res <- suppressMessages(
    ss_power_reg_coef_sensitivity(
      true_var_Y = 1, true_cov_YX = cov_YX, true_cov_XX = Sigma_X,
      which_predictor = 1, desired_power = 0.80,
      G = 200, progress = FALSE
    )
  )
  expect_s3_class(res, "data.frame")
  expect_named(res, c("term", "value", "result_id"))
  expect_true(all(c(
    "total_N", "empirical_power", "analytic_power",
    "mean_reg_coef_j", "mean_R2", "t_crit",
    "true_reg_coef_j"
  ) %in% res$term))
  # The planning inputs are echoed under their own names.
  v <- stats::setNames(res$value, res$term)
  expect_equal(unname(v["p"]), 2)
  expect_equal(unname(v["which_predictor"]), 1)
  expect_equal(unname(v["desired_power"]), 0.80)
  expect_equal(unname(v["alpha_level"]), 0.05)
  expect_equal(unname(v["supposed_reg_coef_j"]), unname(v["true_reg_coef_j"]),
    tolerance = 1e-10
  )
})

test_that(
  base::paste0(
    "ss_power_reg_coef_sensitivity() empirical power agrees with analytic ",
    "at G = 1000"
  ),
  {
    skip_on_cran()
    withr::local_seed(113)
    Sigma_X <- matrix(c(1, 0.3, 0.3, 1), nrow = 2)
    cov_YX <- c(0.4, 0.3)
    res <- suppressMessages(
      ss_power_reg_coef_sensitivity(
        true_var_Y = 1, true_cov_YX = cov_YX, true_cov_XX = Sigma_X,
        which_predictor = 1, desired_power = 0.80,
        G = 1000, progress = FALSE
      )
    )
    emp <- res$value[res$term == "empirical_power"]
    ana <- res$value[res$term == "analytic_power"]
    expect_lt(abs(emp - ana), 0.05)
  }
)

test_that(
  "ss_power_reg_coef_sensitivity() validates which_predictor against p",
  {
    # Out-of-range which_predictor would fall through to ss_power_reg_coef and
    # loop without end (negative-index past length silently makes
    # true_R2_Y_X_without_j equal true_R2_Y_X, so f = 0 and the search never
    # converges). The validation fails fast.
    Sigma_X <- matrix(c(1, 0.3, 0.3, 1), nrow = 2)
    cov_YX <- c(0.4, 0.3)
    expect_error(
      ss_power_reg_coef_sensitivity(
        true_var_Y = 1, true_cov_YX = cov_YX, true_cov_XX = Sigma_X,
        which_predictor = 5, G = 20, progress = FALSE
      ),
      "which_predictor"
    )
    expect_error(
      ss_power_reg_coef_sensitivity(
        true_var_Y = 1, true_cov_YX = cov_YX, true_cov_XX = Sigma_X,
        which_predictor = 0, G = 20, progress = FALSE
      ),
      "which_predictor"
    )
    expect_error(
      ss_power_reg_coef_sensitivity(
        true_var_Y = 1, true_cov_YX = cov_YX, true_cov_XX = Sigma_X,
        which_predictor = 1.5, G = 20, progress = FALSE
      ),
      "which_predictor"
    )
  }
)

test_that(
  base::paste0(
    "ss_power_R2_sensitivity() and ss_power_reg_coef_sensitivity() reject ",
    "bad scalar inputs"
  ),
  {
    Sigma_X <- matrix(c(1, 0.3, 0.3, 1), nrow = 2)
    cov_YX <- c(0.4, 0.3)
    expect_error(
      ss_power_R2_sensitivity(
        true_R2 = 0.3, supposed_R2 = 0.3, p = 5,
        desired_power = 1.5, G = 5, progress = FALSE
      ),
      "desired_power"
    )
    expect_error(
      ss_power_R2_sensitivity(
        true_R2 = 0.3, supposed_R2 = 0.3, p = 5,
        alpha_level = 1.5, G = 5, progress = FALSE
      ),
      "alpha_level"
    )
    expect_error(
      ss_power_R2_sensitivity(
        true_R2 = 0.3, supposed_R2 = 0.3, p = 5,
        G = -1, progress = FALSE
      ),
      "G"
    )
    expect_error(
      ss_power_reg_coef_sensitivity(
        true_var_Y = 1, true_cov_YX = cov_YX, true_cov_XX = Sigma_X,
        which_predictor = 1, desired_power = 2, G = 20, progress = FALSE
      ),
      "desired_power"
    )
  }
)

test_that(
  base::paste0(
    "ss_power_reg_coef_sensitivity() directional test handles negative ",
    "coefficients"
  ),
  {
    # If True_b_j < 0, the rejection rule must use the left tail. Otherwise
    # empirical power collapses to 0 even when the analytic power is large.
    skip_on_cran()
    withr::local_seed(113)
    Sigma_X <- matrix(c(1, 0.3, 0.3, 1), nrow = 2)
    cov_YX_neg <- c(-0.4, 0.0)
    res <- suppressMessages(
      ss_power_reg_coef_sensitivity(
        true_var_Y = 1, true_cov_YX = cov_YX_neg, true_cov_XX = Sigma_X,
        which_predictor = 1, desired_power = 0.80,
        directional = TRUE, G = 1000, progress = FALSE
      )
    )
    emp <- res$value[res$term == "empirical_power"]
    ana <- res$value[res$term == "analytic_power"]
    true_b <- res$value[res$term == "true_reg_coef_j"]
    expect_lt(true_b, 0)
    expect_lt(abs(emp - ana), 0.05)
  }
)

test_that("the fixed design attains the target regression noncentrality", {
  for (design in list(c(3L, 1L), c(6L, 4L), c(20L, 2L), c(61L, 5L))) {
    N <- design[[1L]]
    p <- design[[2L]]
    truth <- 0.4
    Sx <- matrix(0.3, p, p)
    diag(Sx) <- 1
    yx <- rep(0.3, p)
    beta <- solve(Sx, yx)
    variance_y <- drop(crossprod(beta, yx))/truth
    covariance <- rbind(c(variance_y, yx), cbind(yx, Sx))
    residual_variance <- variance_y*(1 - truth)
    withr::local_seed(113L)
    X <- DMAR:::.fixed_R2_predictors(N, numeric(p + 1L), covariance)
    expect_identical(dim(X), c(N, p))
    expect_equal(unname(colMeans(X)), numeric(p), tolerance = 1e-12)
    expect_equal(unname(crossprod(X)/N), Sx, tolerance = 1e-12)
    signal <- drop(X %*% beta)
    measured <- sum((signal - mean(signal))^2)/residual_variance
    expect_close(measured, N*truth/(1 - truth), rel = 1e-12)
  }
})

test_that("the R-squared sensitivity functions reproduce raw regressions", {
  truth <- 0.4
  path <- tempfile(fileext = ".csv")
  withr::defer(unlink(path))
  for (design in list(c(3L, 1L), c(6L, 4L), c(29L, 2L))) {
    N <- design[[1L]]
    p <- design[[2L]]
    Sx <- matrix(0.3, p, p)
    diag(Sx) <- 1
    yx <- rep(0.3, p)
    beta <- solve(Sx, yx)
    variance_y <- drop(crossprod(beta, yx))/truth
    Sigma <- rbind(c(variance_y, yx), cbind(yx, Sx))
    noise_variance <- variance_y*(1 - truth)
    target_lambda <- N*truth/(1 - truth)
    for (random in c(FALSE, TRUE)) {
      withr::local_seed(113L)
      if (!random) {
        raw <- MASS::mvrnorm(N, numeric(p + 1L), Sigma, empirical = TRUE)
        X <- raw[, -1L, drop = FALSE]
        signal <- drop(X %*% beta)
        signal <- signal - mean(signal)
        # Set the signal sum of squares directly from the target lambda.
        signal <- signal*sqrt(target_lambda*noise_variance/sum(signal^2))
      }
      rsq <- numeric(3L)
      omnibus <- numeric(3L)
      for (g in seq_along(rsq)) {
        if (random) {
          joint <- MASS::mvrnorm(N, numeric(p + 1L), Sigma)
          X <- joint[, -1L, drop = FALSE]
          y <- joint[, 1L]
        } else {
          y <- signal + stats::rnorm(N, sd = sqrt(noise_variance))
        }
        rss <- sum(stats::lm.fit(cbind(1, X), y)[["residuals"]]^2)
        tss <- sum((y - mean(y))^2)
        rsq[[g]] <- 1 - rss/tss
        omnibus[[g]] <- ((tss - rss)/p)/(rss/(N - p - 1L))
      }
      a <- list(
        true_R2 = truth, specified_N = N, p = p, G = length(rsq),
        random_predictors = FALSE, generate_random_predictors = random,
        progress = FALSE, seed = 113L, filename = path
      )
      suppressMessages(do.call(
        ss_aipe_R2_sensitivity,
        c(a, list(width = 0.4))
      ))
      estimates <- utils::read.csv(path)
      expect_equal(estimates[["R2"]], rsq, tolerance = 1e-10)
      power <- suppressMessages(do.call(ss_power_R2_sensitivity, a))
      tests <- utils::read.csv(path)
      expect_equal(tests[["R2"]], rsq, tolerance = 1e-10)
      expect_equal(tests[["F_value"]], omnibus, tolerance = 1e-9)
      values <- stats::setNames(power[["value"]], power[["term"]])
      critical <- stats::qf(0.05, p, N - p - 1L, lower.tail = FALSE)
      expect_equal(values[["empirical_power"]], mean(omnibus > critical))
    }
  }
})

test_that("the R-squared simulations refuse impossible covariances", {
  withr::local_seed(113L)
  for (name in c("ss_aipe_R2_sensitivity", "ss_power_R2_sensitivity")) {
    run <- getExportedValue("DMAR", name)
    a <- list(
      true_R2 = 0.4, p = 3L, specified_N = 10L, G = 2L,
      progress = FALSE
    )
    if (name == "ss_aipe_R2_sensitivity") a[["width"]] <- 0.4
    for (bad in list(
      list(true_cor_YX = 0), list(true_cor_XX = 1),
      list(true_cor_XX = -0.5), list(true_cor_XX = -0.6)
    )) {
      call <- a
      call[names(bad)] <- bad
      before <- .Random.seed
      error <- tryCatch(do.call(run, call), error = identity)
      expect_s3_class(error, "dmar_argument_invalid")
      expect_identical(error[["arg"]], names(bad))
      expect_identical(.Random.seed, before)
    }
  }
})

test_that("the starting covariance sets each predictor correlation sign", {
  original <- DMAR:::.fixed_R2_predictors
  recorded <- NULL
  local_mocked_bindings(.fixed_R2_predictors = function(N, population_mean,
                                                        covariance) {
    recorded <<- covariance
    original(N, population_mean, covariance)
  })
  truth <- 0.4
  for (name in c("ss_aipe_R2_sensitivity", "ss_power_R2_sensitivity")) {
    run <- getExportedValue("DMAR", name)
    for (p in c(1L, 3L)) {
      # The one-predictor matrix has no entry for the off-diagonal input.
      r <- if (p == 1L) 2 else -0.3
      for (c_yx in c(-2.5, 0.3)) {
        a <- list(
          true_R2 = truth, specified_N = 20L, p = p,
          true_cor_YX = c_yx, true_cor_XX = r,
          random_predictors = FALSE, generate_random_predictors = FALSE,
          G = 1L, seed = 113L, progress = FALSE
        )
        if (name == "ss_aipe_R2_sensitivity") a[["width"]] <- 0.4
        fit <- do.call(run, a)
        expect_true(is.finite(fit[["value"]][fit[["term"]] == "mean_R2"]))
        expected <- sign(c_yx)*sqrt(truth*(1 + (p - 1L)*r)/p)
        observed <- stats::cov2cor(recorded)[1L, -1L]
        expect_equal(unname(observed), rep(expected, p), tolerance = 1e-12)
        expect_equal(unname(recorded[1L, -1L]), rep(c_yx, p))
      }
    }
  }
})
