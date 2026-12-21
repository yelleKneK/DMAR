test_that("fixed-N sensitivity agrees with a signed bivariate-normal profile", {
  skip_if_not_installed("lavaan")
  model <- "a =~ 1*x; b =~ 1*y; x ~~ 0*x; y ~~ 0*y; b ~ a"
  population <- function(r) {
    S <- matrix(c(1, r, r, 1), 2, dimnames = rep(list(c("x", "y")), 2))
    lavaan::sem(
      model,
      sample.cov = S,
      sample.nobs = 400,
      sample.cov.rescale = FALSE
    )
  }
  fit <- population(0.45)
  alt <- population(0)
  # These settings deliberately separate the test and interval levels.
  N <- 100L
  G <- 3L
  conf <- 0.90
  alpha <- 0.025
  width <- 0.2
  withr::local_seed(8146)
  previous_seed <- .Random.seed
  out <- ss_sem_R2_sensitivity(
    fit,
    list(zero = alt),
    specified_N = N,
    conf_level = conf,
    alpha_level = alpha,
    width = width,
    G = G,
    seed = 123
  )
  expect_identical(.Random.seed, previous_seed)
  expect_s3_class(out, "dmar_tbl")
  expect_equal(out$term, c("planning", "zero"))
  expect_equal(out$true_R2, c(0.45^2, 0), tolerance = 1e-6)
  set.seed(123)
  for (i in seq_along(out$term)) {
    S <- lavaan::lavInspect(list(fit, alt)[[i]], "cov.ov")
    r <- replicate(G, {
      V <- stats::rWishart(1L, N - 1L, S)[, , 1L]
      V[1, 2] / sqrt(V[1, 1] * V[2, 2])
    })
    k <- (1 - r^2) * exp(stats::qchisq(conf, 1L) / N)
    root <- sqrt(r^2 - (r^2 + k) * (1 - k))
    left <- (r - root) / (r^2 + k)
    right <- (r + root) / (r^2 + k)
    lo <- ifelse(left * right <= 0, 0, pmin(left^2, right^2))
    hi <- pmax(left^2, right^2)
    w <- hi - lo
    covered <- lo <= out$true_R2[i] & hi >= out$true_R2[i]
    pwr <- mean(-N * log1p(-r^2) > stats::qchisq(1 - alpha, 1L))
    expect_equal(out$mean_estimate[i], mean(r^2), tolerance = 5e-6)
    expect_equal(out$power[i], pwr)
    expect_equal(out$power_mcse[i], sqrt(pwr * (1 - pwr) / G))
    expect_equal(out$intervals_returned[i], G)
    expect_equal(out$mean_ci_lower[i], mean(lo), tolerance = 5e-6)
    # The limits are accurate to about 1e-6 in R squared, the tolerance of
    # the constrained refits' nonlinear equality.
    expect_lt(abs(out$mean_ci_upper[i] - mean(hi)), 2e-6)
    expect_lt(abs(out$mean_width[i] - mean(w)), 2e-6)
    expect_equal(
      out$mean_width_mcse[i],
      stats::sd(w) / sqrt(G),
      tolerance = 1e-5
    )
    expect_equal(out$coverage_all[i], mean(covered))
    expect_equal(out$coverage_error_conditional[i], mean(covered) - conf)
    expect_equal(out$width_assurance[i], mean(w <= width))
  }
  expect_equal(out$mean_width_change, out$mean_width - out$mean_width[1L])
  expect_equal(out$power_change, out$power - out$power[1L])
  expect_equal(
    out$width_assurance_change,
    out$width_assurance - out$width_assurance[1L]
  )
})

test_that(
  "sensitivity inherits the selected AIPE design and accepts an explicit N",
  {
    skip_if_not_installed("lavaan")
    model <- "a =~ 1*x; b =~ 1*y; x ~~ 0*x; y ~~ 0*y; b ~ a"
    S <- matrix(c(1, 0.6, 0.6, 1), 2, dimnames = rep(list(c("x", "y")), 2))
    fit <- lavaan::sem(model, sample.cov = S, sample.nobs = 400)
    plan <- ss_aipe_sem_R2(
      fit,
      80,
      width = 0.9,
      conf_level = 0.90,
      alpha_level = 0.01,
      G = 2,
      seed = 1
    )
    result <- ss_sem_R2_sensitivity(plan, G = 2, seed = 731)
    direct <- ss_sem_R2_sensitivity(
      fit,
      specified_N = 80,
      width = 0.9,
      conf_level = 0.90,
      alpha_level = 0.01,
      G = 2,
      seed = 731
    )
    columns <- setdiff(names(direct), "result_id")
    expect_identical(
      lapply(columns, function(nm) result[[nm]]),
      lapply(columns, function(nm) direct[[nm]])
    )
    expect_equal(
      result$width_assurance_minus_target,
      result$width_assurance - 0.80
    )
    no_N <- ss_power_sem_R2(
      fit,
      30,
      desired_power = 0.99,
      alpha_level = 1e-8,
      G = 2,
      seed = 731
    )
    expect_true(is.na(no_N$necessary_N))
    expect_error(ss_sem_R2_sensitivity(no_N, G = 2), "without a selected N")
    evaluated <- ss_sem_R2_sensitivity(no_N, specified_N = 50, G = 2, seed = 16)
    expect_equal(evaluated$specified_N, 50L)
    expect_true(is.na(evaluated$width_assurance))
  }
)

test_that("sensitivity rejects invalid controls and ambiguous scenario names", {
  expect_error(ss_sem_R2_sensitivity(NULL), "specified_N")
  expect_error(
    ss_sem_R2_sensitivity(NULL, specified_N = 10, G = 1),
    class = "dmar_count_invalid"
  )
  for (bad in list(
    list(NULL),
    list(planning = NULL),
    list(a = NULL, a = NULL),
    list(example = 1)
  )) {
    expect_error(
      ss_sem_R2_sensitivity(NULL, bad, specified_N = 10),
      class = "dmar_argument_invalid"
    )
  }
})

test_that(
  "a misspecified measurement model stays fixed throughout sensitivity",
  {
    skip_if_not_installed("lavaan")
    S <- matrix(c(1, 0.45, 0.45, 1), 2, dimnames = rep(list(c("x", "y")), 2))
    template <- "a =~ 1*x; b =~ 1*y; x ~~ ERR*x; y ~~ ERR*y; b ~ a"
    fit_at <- function(error_var) {
      lavaan::sem(
        gsub("ERR", error_var, template),
        sample.cov = S,
        sample.nobs = 1000,
        sample.cov.rescale = FALSE
      )
    }
    planned <- fit_at(".2")
    exact <- fit_at("0")
    N <- 160L
    G <- 2L
    out <- ss_sem_R2_sensitivity(
      planned,
      list(perfect_indicators = exact),
      specified_N = N,
      G = G,
      seed = 71
    )
    expect_equal(out$true_R2, c(0.45^2 / 0.8^2, 0.45^2), tolerance = 1e-7)
    withr::local_seed(71)
    for (i in seq_len(G)) stats::rWishart(1L, N - 1L, S)
    corrected <- replicate(G, {
      obs <- stats::rWishart(1L, N - 1L, S)[, , 1L] / N
      obs[1, 2]^2 / ((obs[1, 1] - 0.2) * (obs[2, 2] - 0.2))
    })
    expect_equal(out$mean_estimate[2L], mean(corrected), tolerance = 1e-6)
    expect_equal(out$bias[2L], mean(corrected) - 0.45^2, tolerance = 1e-6)
  }
)
