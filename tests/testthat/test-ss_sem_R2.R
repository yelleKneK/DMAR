sem_R2_bivariate_fit <- function(rho) {
  S <- matrix(c(1, rho, rho, 1), 2L, dimnames = list(c("x", "y"), c("x", "y")))
  lavaan::sem(
    "a =~ 1*x; b =~ 1*y; x ~~ 0*x; y ~~ 0*y; b ~ a",
    sample.cov = S,
    sample.nobs = 200L,
    sample.cov.rescale = FALSE
  )
}

test_that(
  "the planning engine recovers the analytic bivariate profile and LR test",
  {
    skip_if_not_installed("lavaan")
    N <- 75L
    G <- 4L
    S <- matrix(c(1, -0.30, -0.30, 1), 2L)
    fit <- sem_R2_bivariate_fit(-0.30)
    local_seed <- 835L
    withr::local_seed(195L)
    before <- .Random.seed
    ans <- ss_aipe_sem_R2(
      fit,
      N,
      width = 0.20,
      assurance = 0.60,
      alpha_level = 0.01,
      conf_level = 0.90,
      G = G,
      seed = local_seed
    )
    expect_identical(.Random.seed, before)
    # Closed form signed likelihood limits for perfectly measured normal
    # variables.
    # Wishart sufficient statistics have a different RNG stream from raw rnorm
    # data.
    withr::local_seed(local_seed)
    draws <- stats::rWishart(G, N - 1L, S)
    rho <- apply(draws, 3L, function(s) stats::cov2cor(s)[1L, 2L])
    k <- (1 - rho^2) * exp(stats::qchisq(0.90, 1L) / N)
    h <- sqrt(rho^2 - (rho^2 + k) * (1 - k))
    signed_low <- (rho - h) / (rho^2 + k)
    signed_high <- (rho + h) / (rho^2 + k)
    lo <- ifelse(
      signed_low * signed_high <= 0,
      0,
      pmin(signed_low^2, signed_high^2)
    )
    hi <- pmax(signed_low^2, signed_high^2)
    rejects <- -N * log1p(-rho^2) > stats::qchisq(0.99, 1L)
    expect_equal(ans$true_R2, 0.09, tolerance = 1e-6)
    expect_equal(ans$mean_estimate, mean(rho^2), tolerance = 1e-6)
    expect_equal(ans$power, mean(rejects))
    expect_equal(ans$power_mcse, sqrt(mean(rejects) * (1 - mean(rejects)) / G))
    expect_equal(ans$intervals_returned, G)
    expect_equal(ans$mean_ci_lower, mean(lo), tolerance = 1e-5)
    expect_equal(ans$mean_ci_upper, mean(hi), tolerance = 1e-5)
    expect_equal(
      ans$mean_width_mcse,
      stats::sd(hi - lo) / sqrt(G),
      tolerance = 1e-5
    )
    expect_equal(ans$covered, sum(lo <= 0.09 & hi >= 0.09))
    expect_equal(ans$width_assurance, mean(hi - lo <= 0.20))
    expect_equal(ans$coverage_all, ans$coverage_conditional)
    expect_equal(
      ans$covered_and_narrow,
      sum(lo <= 0.09 & hi >= 0.09 & hi - lo <= 0.20)
    )
    expect_equal(
      ans$necessary_N,
      if (mean(hi - lo <= 0.20) >= 0.60) N else NA_integer_
    )
    power <- ss_power_sem_R2(
      fit,
      candidate_N = N,
      alpha_level = 0.01,
      desired_power = 0.80,
      G = G,
      seed = local_seed
    )
    expect_equal(power$power, mean(rejects))
    expect_equal(power$tests_returned, G)
    expect_false("mean_width" %in% names(power))
    expect_equal(attr(power, "planning")$outcome, "b")
  }
)

test_that("selection uses distinct evaluated N and allows an unmet design", {
  skip_if_not_installed("lavaan")
  fit <- sem_R2_bivariate_fit(0.60)
  grid <- ss_power_sem_R2(
    fit,
    candidate_N = c(120, 80, 80),
    desired_power = 0.50,
    G = 2,
    seed = 111
  )
  expect_equal(grid$specified_N, c(80L, 120L))
  expect_equal(grid$necessary_N, c(80L, 80L))
  grid <- ss_aipe_sem_R2(
    fit,
    candidate_N = 90L,
    width = 0.001,
    assurance = NULL,
    G = 2,
    seed = 111
  )
  expect_true(is.na(grid$necessary_N))
  expect_gt(grid$mean_width, 0.001)
  expect_error(ss_power_sem_R2(fit, 2), class = "dmar_count_invalid")
  expect_error(ss_power_sem_R2(fit, c(20, 25.5)), class = "dmar_count_invalid")
  expect_error(
    ss_power_sem_R2(fit, 80, desired_power = 1),
    class = "dmar_desired_power_invalid"
  )
  expect_error(
    ss_aipe_sem_R2(fit, 80, width = -0.1),
    class = "dmar_argument_invalid"
  )
})

test_that(
  "a multi-slope null returns intervals that start at zero",
  {
    skip_if_not_installed("lavaan")
    vars <- c("x", "z", "y")
    S <- diag(3L)
    dimnames(S) <- list(vars, vars)
    model <- "a =~ 1*x; b =~ 1*z; c =~ 1*y
            x ~~ 0*x; z ~~ 0*z; y ~~ 0*y; c ~ a + b"
    fit <- lavaan::sem(model, sample.cov = S, sample.nobs = 200L)
    ans <- ss_aipe_sem_R2(fit, 150L, 0.25, G = 3L, seed = 434L)
    expect_equal(ans$true_R2, 0, tolerance = 1e-7)
    expect_equal(ans$tests_returned, 3)
    # No attempt rejects the joint null, so every interval starts at zero
    # and covers the population value.
    expect_equal(ans$rejected, 0)
    expect_equal(ans$intervals_returned, 3)
    expect_equal(ans$endpoint_failed, 0)
    expect_equal(ans$mean_ci_lower, 0)
    expect_gt(ans$mean_ci_upper, 0)
    expect_equal(ans$coverage_all, 1)
    expect_equal(ans$width_assurance, 1)
    expect_equal(ans$covered_and_narrow, 3)
    expect_false("null_compatible" %in% names(ans))
    expect_equal(ans$necessary_N, 150L)
  }
)

test_that(
  "an AIPE plan reports availability and warns on the conditional criterion",
  {
    skip_if_not_installed("lavaan")
    fit <- sem_R2_bivariate_fit(0.30)
    # Each run of five attempts: two without a usable fit, one endpoint
    # failure, and two intervals of full width .10.
    draws <- data.frame(
      estimate = c(NA, NA, 0.09, 0.10, 0.11),
      p_value = c(NA, NA, 0.001, 0.001, 0.001),
      lower = c(NA, NA, NA, 0.05, 0.06),
      upper = c(NA, NA, NA, 0.15, 0.16),
      status = c("fit_failed", "fit_failed", "endpoint_failed",
                 "interior", "interior")
    )
    attempts <- new.env(parent = emptyenv())
    attempts$count <- 0L
    local_mocked_bindings(.sem_R2_plan_trial = function(...) {
      attempts$count <- attempts$count + 1L
      draws[(attempts$count - 1L) %% 5L + 1L, ]
    })
    expect_warning(
      plan <- ss_aipe_sem_R2(fit, 100L, width = 0.12, assurance = NULL,
                             G = 5L, seed = 1L),
      "3 of 5 attempted studies returned no interval",
      class = "dmar_result_qualified"
    )
    expect_equal(plan$necessary_N, 100L)
    expect_equal(plan$interval_availability, 0.4)
    expect_equal(plan$interval_availability_mcse, sqrt(0.4*0.6/5))
    expect_equal(
      c(plan$interval_availability_mc_lower,
        plan$interval_availability_mc_upper),
      unname(stats::binom.test(2, 5)$conf.int[1:2])
    )
    expect_identical(
      match(c("interval_availability", "interval_availability_mcse"),
            names(plan)),
      match("interval_availability", names(plan)) + 0:1
    )
    expect_identical(attr(plan, "analysis_notes"), c(
      "N = 100 selected on mean full width among returned intervals.",
      paste0("2 of 5 attempts returned an interval (1 with an endpoint ",
             "failure, 2 without a usable fit or test)."),
      "Mean full width of the 2 returned intervals: 0.100.",
      "2 of 5 attempts returned an interval no wider than 0.12."
    ))
    # The default criterion counts the three attempts as not meeting the
    # target: .40 falls short of .80, so no size is selected or reported.
    expect_no_warning(
      default <- ss_aipe_sem_R2(fit, 100L, width = 0.12, G = 5L, seed = 1L)
    )
    expect_true(is.na(default$necessary_N))
    expect_null(attr(default, "analysis_notes"))
    expect_no_warning(
      met <- ss_aipe_sem_R2(fit, 100L, width = 0.12, assurance = 0.40,
                            G = 5L, seed = 1L)
    )
    expect_identical(
      attr(met, "analysis_notes")[1L],
      "N = 100 selected on width assurance of at least 0.4."
    )
  }
)

test_that(
  "a failed endpoint preserves power and does not count as a narrow interval",
  {
    skip_if_not_installed("lavaan")
    fit <- sem_R2_bivariate_fit(0.65)
    local_mocked_bindings(
      .sem_R2_complete_interval = function(...) stop("no bracket")
    )
    x <- ss_aipe_sem_R2(fit, 160L, width = 0.4, G = 2L, seed = 483L)
    expect_equal(x$tests_returned, 2L)
    expect_equal(x$rejected, 2L)
    expect_equal(x$endpoint_failed, 2L)
    expect_equal(x$intervals_returned, 0L)
    expect_equal(x$power_mc_lower, unname(stats::binom.test(2, 2)$conf.int[1L]))
    expect_equal(
      x$width_assurance_mc_upper,
      unname(stats::binom.test(0, 2)$conf.int[2L])
    )
    expect_equal(x$covered_and_narrow_rate, 0)
  }
)

test_that(
  "a saved FIML pilot generates complete studies with its mean structure",
  {
    skip_if_not_installed("lavaan")
    model <- "visual =~ x1+x2+x3; speed =~ x7+x8+x9; speed ~ visual"
    fit <- local({
      d <- lavaan::HolzingerSwineford1939
      d$x1[seq.int(1L, 300L, by = 6L)] <- NA
      lavaan::sem(model, data = d, std.lv = TRUE, missing = "fiml")
    })
    setup <- .sem_R2_plan_setup(fit)
    expect_equal(
      setup$mu,
      as.numeric(lavaan::lavInspect(fit, "mean.ov")),
      ignore_attr = TRUE
    )
    # Regenerate the same complete study and fit it independently from syntax.
    N <- 350L
    withr::local_seed(23L)
    S <- stats::rWishart(1L, N - 1L, setup$sigma)[, , 1L] / N
    dimnames(S) <- dimnames(setup$sigma)
    mu <- setup$mu +
      drop(stats::rnorm(length(setup$mu)) %*% chol(setup$sigma)) / sqrt(N)
    explicit <- lavaan::sem(
      model,
      sample.cov = S,
      sample.nobs = N,
      sample.mean = mu,
      std.lv = TRUE,
      sample.cov.rescale = FALSE
    )
    withr::local_seed(23L)
    x <- .sem_R2_plan_refit(setup, N)
    expect_equal(
      unname(lavaan::coef(x)),
      unname(lavaan::coef(explicit)),
      tolerance = 1e-5
    )
    expect_equal(
      as.numeric(lavaan::logLik(x)),
      as.numeric(lavaan::logLik(explicit)),
      tolerance = 1e-6
    )
  }
)
