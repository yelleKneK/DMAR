test_that(
  "noncentral limits achieve small tails in independent distributions",
  {
    for (tail in c(1e-12, 1e-17, 1e-20, 1e-30)) {
      chi <- ci_nc_chisq(180,
        conf_level = NULL, df = 1,
        alpha_lower = tail, alpha_upper = 0.025
      )
      nc <- sqrt(chi$value[chi$term == "ci_lower"])
      exact <- stats::pnorm(sqrt(180) - nc, lower.tail = FALSE) +
        stats::pnorm(-sqrt(180) - nc)
      expect_lt(abs(exact/tail - 1), 1e-7)
      expect_lt(abs(chi$prob_greater[1L]/tail - 1), 1e-7)

      fit <- ci_nc_F(300,
        conf_level = NULL, df_1 = 1, df_2 = 200,
        alpha_lower = tail, alpha_upper = 0.025
      )
      nc <- sqrt(fit$value[fit$term == "ci_lower"])
      # A one-df noncentral F is the square of a shifted normal divided by
      # an independent central chi square per df. Scale before integrating
      # to test relative accuracy even for the smallest target.
      scaled <- stats::integrate(function(v) {
        z <- sqrt(300*v/200)
        (stats::pnorm(z - nc, lower.tail = FALSE) +
           stats::pnorm(-z - nc))*stats::dchisq(v, 200)/tail
      }, 0, 1000, rel.tol = 1e-10)$value
      expect_lt(abs(scaled - 1), 1e-7)
      expect_lt(abs(fit$prob_greater[1L]/tail - 1), 1e-7)
    }
  }
)

test_that(
  "both noncentral upper limits retain small lower-tail probabilities",
  {
    target <- 1e-25
    chi <- ci_nc_chisq(16,
      df = 1, conf_level = NULL, alpha_lower = 0.025,
      alpha_upper = target
    )
    nc <- sqrt(chi$value[chi$term == "ci_upper"])
    p <- stats::pnorm(4 - nc) - stats::pnorm(-4 - nc)
    expect_lt(abs(p/target - 1), 1e-7)

    # With two denominator degrees of freedom, conditioning on the
    # numerator yields its Laplace transform as the noncentral F CDF.
    fit <- ci_nc_F(9,
      df_1 = 2, df_2 = 2, conf_level = NULL,
      alpha_lower = 0, alpha_upper = target
    )
    nc <- fit$value[fit$term == "ci_upper"]
    log_reference <- log(9/10) - nc/20
    expect_lt(abs(log_reference - log(target)), 1e-7)
    expect_lt(abs(fit$prob_less[2L]/target - 1), 1e-7)
  }
)

test_that("tail areas and inversion tolerance require finite scalars", {
  calls <- list(
    ci_nc_t = list(ncp = 3, df = 12),
    ci_nc_F = list(F_value = 6, df_1 = 5, df_2 = 100),
    ci_nc_chisq = list(chisq = 6, df = 3)
  )
  for (fn in names(calls)) {
    for (arg in c("tol", "alpha_lower", "alpha_upper")) {
      defaults <- if (arg == "tol") {
        calls[[fn]]
      } else {
        c(calls[[fn]], list(
          conf_level = NULL, alpha_lower = 0.025,
          alpha_upper = 0.025
        ))
      }
      for (bad in list(TRUE, "0.05", c(0.01, 0.02), NaN, Inf)) {
        args <- defaults
        args[[arg]] <- bad
        err <- tryCatch(do.call(getExportedValue("DMAR", fn), args),
          error = identity
        )
        expect_s3_class(err, "dmar_argument_invalid")
        expect_identical(err$arg, arg)
      }
    }
  }
})

test_that("small-tail computation reports its numerical limit", {
  err <- tryCatch(
                  ci_nc_F(1e10,
                    df_1 = 1, df_2 = 200,
                    conf_level = NULL, alpha_lower = 1e-20,
                    alpha_upper = 0
                  ), error = identity)
  expect_s3_class(err, "dmar_computation_failed")
  expect_match(conditionMessage(err), "more than 250001 Poisson terms")
})

test_that("one-sided limits report the probabilities at the zero boundary", {
  # F(2, 2) at one and chi-square(2) at twice log(2) are both medians.
  calls <- list(
    list(ci_nc_F, F_value = 1, df_1 = 2, df_2 = 2),
    list(ci_nc_chisq, chisq = 2*log(2), df = 2)
  )
  for (args in calls) {
    result <- do.call(args[[1L]], c(args[-1L], list(
      conf_level = NULL, alpha_lower = 0, alpha_upper = 0.05
    )))
    expect_equal(result[["prob_less"]][1L], 0.5, tolerance = 1e-15)
    expect_equal(result[["prob_greater"]][1L], 0.5, tolerance = 1e-15)
    at_boundary <- do.call(args[[1L]], c(args[-1L], list(
      conf_level = NULL, alpha_lower = 0,
      alpha_upper = result[["prob_less"]][1L]
    )))
    expect_identical(at_boundary[["value"]], c(0, 0))
    expect_equal(at_boundary[["prob_less"]], c(0.5, 0.5), tolerance = 1e-15)
  }
})

test_that("R-squared intervals include the attainable zero upper limit", {
  # With two numerator and denominator df, F = 1 is the exact null median.
  # Use each engine's central CDF at that median to test exact equality.
  for (random in c(FALSE, TRUE)) {
    central <- if (random) {
      .random_R2_cdf(R2_obs = 0.5, rho2 = 0, N = 5, p = 2)
    } else {
      stats::pf(1, 2, 2)
    }
    expect_equal(central, 0.5, tolerance = 1e-15)
    fit <- ci_R2(
      R2 = 0.5, N = 5, p = 2, random_predictors = random,
      alpha_lower = 0, alpha_upper = central
    )
    expect_identical(fit[["value"]][fit[["term"]] == "ci_upper"], 0)
  }
  fast <- .ci_R2_random_limits_fast(0.5, 5, 2, 0.2, central)
  expect_identical(fast, c(0, 0))
})

test_that(
  "large noncentral F tails agree with a direct positive Poisson mixture",
  {
    for (df2 in c(3.5, 100, 11345)) {
      nc <- 6e5
      df1 <- 5
      x <- nc/df1
      j <- seq(
        stats::qpois(1e-16, nc/2),
        stats::qpois(1e-16, nc/2, lower.tail = FALSE)
      )
      weight <- stats::dpois(j, nc/2)
      complement <- df2/(df1*x + df2)
      for (lower in c(TRUE, FALSE)) {
        direct <- sum(
                      weight*stats::pbeta(complement, df2/2, df1/2 + j,
                        lower.tail = !lower
                      ))
        got <- exp(.dmar_ncf_log_tail(x, df1, df2, nc, lower, 0.025))
        expect_equal(got, direct, tolerance = 1e-10)
      }
    }
  }
)
