# The bootstraps in this file are mechanics tests run with a small B; the
# rule on the number of replications is tested in test-dmar_bootstrap.R.
local_small_B()

# Tests for the model implied estimator of reliability_alpha(): coefficient
# alpha read off the tau-equivalent single-factor model fit by maximum
# likelihood. The analytic (closed-form equation) estimator is tested in
# test-reliability_alpha.R.

# Tests for reliability_alpha(estimator = "model_implied"): the tau-equivalent
# model
# estimate of coefficient alpha with model-based intervals. Anchored to
# MBESS::ci.reliability(type = "alpha-analytic").

skip_if_not_installed("lavaan")

.make_alpha_sample <- function() {
  J <- 6
  N <- 250
  loadings <- seq(0.4, 0.8, length.out = J)
  eta <- rnorm(N)
  errors <- matrix(rnorm(N*J), N, J) %*% diag(sqrt(1 - loadings^2))
  items_continuous <- sweep(
    matrix(rep(eta, J), N, J), 2, loadings,
    `*`
  ) + errors
  colnames(items_continuous) <- paste0("y", seq_len(J))
  S_continuous <- cov(items_continuous)
  list(
    N = N,
    items_continuous = items_continuous,
    S_continuous = S_continuous
  )
}


test_that("the point estimate matches MBESS type = 'alpha-analytic'", {
  withr::local_seed(113)
  items_continuous <- .make_alpha_sample()[["items_continuous"]]
  r <- reliability_alpha(
    estimator = "model_implied", data = items_continuous,
    ci_method = "none"
  )
  est <- r$value[r$term == "estimate"]
  expect_identical(attr(r, "coefficient"), "alpha")
  expect_identical(attr(r, "estimator"), "model_implied")

  # Pinned from MBESS::ci.reliability (MBESS 4.9.3).
  expect_equal(est, 0.8086414182034473, tolerance = 1e-6)
})

test_that("the ML Wald interval is close to the MBESS ml interval", {
  withr::local_seed(113)
  items_continuous <- .make_alpha_sample()[["items_continuous"]]
  r <- reliability_alpha(
    estimator = "model_implied", data = items_continuous,
    ci_method = "ml"
  )
  # Pinned from MBESS::ci.reliability (MBESS 4.9.3).
  expect_equal(r$value[r$term == "ci_lower"], 0.7720506085969179,
    tolerance = 2e-3
  )
  expect_equal(r$value[r$term == "ci_upper"], 0.8452322278099766,
    tolerance = 2e-3
  )
})

test_that("robust alpha uses the MLR sandwich with unequal loadings", {
  withr::local_seed(428)
  loadings <- c(1, 2, 0.5, 3, 1.5, 0.8)
  residuals <- c(1, 1, 1, 2, 0.5, 1)
  sigma <- tcrossprod(loadings) + diag(residuals)
  items <- as.data.frame(matrix(rnorm(600), nrow = 100) %*% chol(sigma))
  names(items) <- paste0("y", 1:6)
  # Define the compound parameter in an independent CFA so lavaan computes
  # its delta-method standard error with the default information for MLR.
  model <- "
    factor =~ a*y1 + a*y2 + a*y3 + a*y4 + a*y5 + a*y6
    y1 ~~ v1*y1
    y2 ~~ v2*y2
    y3 ~~ v3*y3
    y4 ~~ v4*y4
    y5 ~~ v5*y5
    y6 ~~ v6*y6
    alpha := (6*a)^2 / ((6*a)^2 + v1 + v2 + v3 + v4 + v5 + v6)
  "
  fit <- lavaan::cfa(model, data = items, std.lv = TRUE, estimator = "MLR")
  estimates <- lavaan::parameterEstimates(fit)
  reference <- estimates[estimates$op == ":=", ]
  estimate <- reference$est
  se <- reference$se
  probabilities <- c(0.025, 0.975)
  expected <- list(
    mlr = estimate + stats::qnorm(probabilities)*se,
    mlr_logistic = stats::plogis(
      stats::qlogis(estimate) + stats::qnorm(probabilities)*se /
        (estimate*(1 - estimate))
    )
  )
  for (method in names(expected)) {
    result <- reliability_alpha(items, estimator = "model_implied",
      ci_method = method
    )
    rows <- match(c("estimate", "se", "ci_lower", "ci_upper"), result$term)
    expect_equal(result$value[rows], c(estimate, se, expected[[method]]),
      tolerance = 1e-7
    )
  }
})

test_that("the likelihood interval matches MBESS interval.type = 'll'", {
  # one likelihood profile; the point estimate anchor above runs on CRAN
  skip_on_cran()
  withr::local_seed(113)
  items_continuous <- .make_alpha_sample()[["items_continuous"]]
  r <- reliability_alpha(
    estimator = "model_implied", data = items_continuous,
    ci_method = "likelihood"
  )
  # Pinned from MBESS::ci.reliability (MBESS 4.9.3).
  expect_equal(r$value[r$term == "ci_lower"], 0.7691511985556565,
    tolerance = 5e-4
  )
  expect_equal(r$value[r$term == "ci_upper"], 0.8426612898906286,
    tolerance = 5e-4
  )
})

test_that("intervals bracket the estimate and covariance input works", {
  withr::local_seed(113)
  fixture <- .make_alpha_sample()
  N <- fixture[["N"]]
  items_continuous <- fixture[["items_continuous"]]
  S_continuous <- fixture[["S_continuous"]]
  for (m in c("mlr", "ml")) {
    r <- reliability_alpha(
      estimator = "model_implied", data = items_continuous,
      ci_method = m
    )
    est <- r$value[r$term == "estimate"]
    expect_lte(r$value[r$term == "ci_lower"], est)
    expect_gte(r$value[r$term == "ci_upper"], est)
  }
  r_S <- reliability_alpha(
    estimator = "model_implied", S = S_continuous, N = N,
    ci_method = "ml"
  )
  r_d <- reliability_alpha(
    estimator = "model_implied", data = items_continuous,
    ci_method = "ml"
  )
  expect_equal(r_S$value[r_S$term == "estimate"],
    r_d$value[r_d$term == "estimate"],
    tolerance = 1e-6
  )
})

test_that(
  "the model estimate is near, but not identical to, the sample alpha",
  {
    withr::local_seed(113)
    items_continuous <- .make_alpha_sample()[["items_continuous"]]
    r_model <- reliability_alpha(
      estimator = "model_implied", data = items_continuous,
      ci_method = "none"
    )
    r_sample <- reliability_alpha(
      data = items_continuous,
      ci_method = "none"
    )
    a_model <- r_model$value[r_model$term == "estimate"]
    a_sample <- r_sample$value[r_sample$term == "estimate"]
    expect_lt(abs(a_model - a_sample), 0.02)
    expect_false(isTRUE(all.equal(a_model, a_sample, tolerance = 1e-10)))
  }
)

test_that("raw-data-only methods error with covariance input", {
  withr::local_seed(113)
  fixture <- .make_alpha_sample()
  N <- fixture[["N"]]
  S_continuous <- fixture[["S_continuous"]]
  for (m in c("mlr", "adf", "percentile", "bca")) {
    expect_error(
      reliability_alpha(
        estimator = "model_implied", S = S_continuous, N = N,
        ci_method = m
      ),
      regexp = "requires raw 'data'"
    )
  }
})

test_that(
  "reliability() dispatches the model implied estimator with the S fallback",
  {
    withr::local_seed(113)
    fixture <- .make_alpha_sample()
    N <- fixture[["N"]]
    items_continuous <- fixture[["items_continuous"]]
    S_continuous <- fixture[["S_continuous"]]
    r_wrap <- reliability(
      data = items_continuous, type = "alpha",
      estimator = "model_implied",
      ci_method = "ml"
    )
    r_direct <- reliability_alpha(
      estimator = "model_implied", data = items_continuous,
      ci_method = "ml"
    )
    expect_equal(r_wrap$value, r_direct$value)
    expect_equal(attr(r_wrap, "coefficient"), "alpha")
    expect_equal(attr(r_wrap, "estimator"), "model_implied")

    r_S <- reliability(
      S = S_continuous, N = N, type = "alpha",
      estimator = "model_implied"
    )
    expect_equal(attr(r_S, "ci_method"), "ml")
  }
)

test_that(
  "the tau-equivalent bootstrap refits by ML, whose estimate equals MLR's",
  {
    withr::local_seed(113)
    items_continuous <- .make_alpha_sample()[["items_continuous"]]
    # ML and MLR give the same estimates to machine precision, so compare the
    # bootstrap refits from both estimators.
    ml <- .omega_fit_cfa(
      data = items_continuous, equal_loadings = TRUE,
      estimator = "ML", se = "none"
    )
    mlr <- .omega_fit_cfa(
      data = items_continuous, equal_loadings = TRUE,
      estimator = "MLR", se = "none"
    )
    expect_identical(ml$omega, mlr$omega)
    expect_identical(ml$errors, mlr$errors)
  }
)

test_that(
  base::paste0(
    "an improper tau-equivalent solution whose error variances sum below ",
    "zero is refused"
  ),
  {
    fit <- list(
      converged = TRUE, improper = TRUE, no_solution = FALSE,
      errors = c(-2, 0.5, 0.5), omega = 1.4,
      items = c("y1", "y2", "y3")
    )
    expect_error(
      .omega_point_gate(fit, model = "tau-equivalent single-factor"),
      base::paste0(
        "The tau-equivalent single-factor solution is improper beyond use: ",
        "the error variance of y1 \\(-2\\) is negative"
      )
    )
    ok <- fit
    ok$errors <- c(-0.1, 0.5, 0.5)
    expect_warning(
      .omega_point_gate(ok),
      "Heywood case\\): the error variance of y1 is -0\\.1"
    )
    # The bootstrap's view: a coefficient from an improper solution
    # carries the reason, and a solution with no coefficient gives none.
    expect_identical(attr(.omega_point_value(ok), "dmar_reason"), "improper")
    expect_identical(as.numeric(.omega_point_value(ok)), 1.4)
    none <- .omega_point_value(fit)
    expect_true(is.na(none))
    expect_identical(attr(none, "dmar_reason"), "improper")
  }
)

test_that(
  "the tau-equivalent bootstrap treats improper replications by the rule",
  {
    withr::local_seed(113)
    items_continuous <- .make_alpha_sample()[["items_continuous"]]
    r <- reliability_alpha(
      estimator = "model_implied", data = items_continuous,
      ci_method = "percentile", B = 40, seed = 113,
      improper = "drop"
    )
    bs <- attr(r, "bootstrap")
    expect_identical(bs$improper_rule, "drop")
    expect_identical(bs$improper + bs$improper_kept, 0L)
    ok <- list(
      converged = TRUE, improper = TRUE, no_solution = FALSE,
      errors = c(-0.1, 0.5, 0.5), omega = 0.8,
      items = c("y1", "y2", "y3")
    )
    expect_error(
      .omega_point_gate(ok, improper = "drop", bootstrap = TRUE),
      "improper = \"drop\""
    )
    expect_warning(
      .omega_point_gate(ok, improper = "drop", bootstrap = FALSE),
      "Heywood"
    )
  }
)
