test_that(
  "fitted latent R squared profiles reproduce independent ML fits",
  {
    skip_if_not_installed("lavaan")
    # Both objects named in the original fit call have left scope.
    fit <- local({
      model <- "visual =~ x1+x2+x3; textual =~ x4+x5+x6; speed =~ x7+x8+x9;
              speed ~ visual + textual"
      observations <- lavaan::HolzingerSwineford1939
      lavaan::sem(model, data = observations)
    })
    coefficients <- lavaan::coef(fit)
    x <- ci_sem_R2(fit)
    expect_s3_class(x, "dmar_tbl")
    expect_identical(x$term, "speed")
    expect_identical(x$interval_status, "interior")
    expect_equal(x$estimate, 0.22712796, tolerance = 1e-6)
    # The upper limit is the one-degree-of-freedom crossing of an independent
    # OpenMx model. With two slopes the lower limit is the crossing of the
    # two-degree-of-freedom cutoff: a direct lavaan fit of the original
    # syntax with the R squared fixed by a nonlinear equality crosses
    # qchisq(.95, 2) at .0738684254.
    expect_equal(x$ci_lower, 0.07386843, tolerance = 1e-5)
    expect_equal(x$ci_upper, 0.40302101, tolerance = 1e-5)
    expect_equal(x$LR_zero, 32.640707, tolerance = 1e-6)
    expect_equal(x$df_zero, 2L)
    expect_equal(x$p_value, stats::pchisq(x$LR_zero, 2, lower.tail = FALSE))
    expect_identical(lavaan::coef(fit), coefficients)
    expect_equal(generics::tidy(x)$estimate, x$estimate)
    expect_equal(attr(x, "conf_level"), 0.95)
    expect_error(ci_sem_R2(fit, "x1"), class = "dmar_argument_invalid")
  }
)

test_that(
  "a retained joint null starts the interval at zero",
  {
    skip_if_not_installed("lavaan")
    model <- "visual =~ x1+x2+x3; textual =~ x4+x5+x6; speed =~ x7+x8+x9;
            speed ~ slope*visual + textual"
    d <- lavaan::HolzingerSwineford1939[paste0("x", 1:9)]
    S <- stats::cov(d)
    S[1:6, 7:9] <- S[7:9, 1:6] <- 0
    fit <- lavaan::sem(model, sample.cov = S, sample.nobs = nrow(d))
    x <- ci_sem_R2(fit, "speed", conf_level = 0.90)
    expect_lt(abs(x$estimate), 1e-7)
    expect_equal(x$df_zero, 2L)
    expect_lt(x$LR_zero, 1e-5)
    expect_identical(x$interval_status, "includes_zero")
    expect_identical(x$ci_lower, 0)
    # Every slope of the fit is zero. A direct lavaan fit of the same syntax
    # with the R squared fixed by a nonlinear equality, started from
    # nonzero slopes, crosses qchisq(.90, 1) at .0195020538.
    # The constrained refits meet that equality to about 1e-6 in R squared.
    expect_lt(abs(x$ci_upper - 0.0195020538), 2e-6)
    expect_equal(attr(x, "conf_level"), 0.90)
  }
)

test_that(
  "two slopes: the joint test sets the lower limit and one df the upper",
  {
    skip_if_not_installed("lavaan")
    # Perfectly measured x, z and y, with z uncorrelated with x and y and the
    # predictor covariance fixed at zero. At every R squared the constrained
    # maximum puts no weight on z, so the profile is the bivariate normal
    # correlation profile of x and y, with analytic crossings. The joint
    # test of both slopes is -N log(1 - r^2).
    N <- 200L
    model <- "a =~ 1*x; b =~ 1*z; c =~ 1*y; a ~~ 0*b
              x ~~ 0*x; z ~~ 0*z; y ~~ 0*y; c ~ a + b"
    crossings <- function(r, cutoff) {
      k <- (1 - r^2) * exp(cutoff / N)
      ((r + c(-1, 1) * sqrt(r^2 - (r^2 + k) * (1 - k))) / (r^2 + k))^2
    }
    vars <- c("x", "z", "y")
    for (r in c(0.15, 0.25)) {
      S <- diag(3L)
      dimnames(S) <- list(vars, vars)
      S["x", "y"] <- S["y", "x"] <- r
      fit <- lavaan::sem(model, sample.cov = S, sample.nobs = N)
      x <- ci_sem_R2(fit, "c")
      expect_equal(x$LR_zero, -N * log(1 - r^2), tolerance = 1e-6)
      # The constrained refits meet their nonlinear equality to about 1e-6
      # in R squared, which is the accuracy of the limits.
      expect_lt(
        abs(x$ci_upper - crossings(r, stats::qchisq(0.95, 1))[2L]), 2e-6
      )
      if (r == 0.15) {
        # 4.55 is beyond the one-df cutoff but within the two-df cutoff.
        expect_gt(x$LR_zero, stats::qchisq(0.95, 1))
        expect_lt(x$LR_zero, stats::qchisq(0.95, 2))
        expect_identical(x$ci_lower, 0)
        expect_identical(x$interval_status, "includes_zero")
      } else {
        expect_lt(
          abs(x$ci_lower - crossings(r, stats::qchisq(0.95, 2))[1L]), 2e-6
        )
        expect_gt(x$ci_lower, 0)
        expect_identical(x$interval_status, "interior")
      }
    }
  }
)

test_that("joint ML scope and the selected latent regression are checked", {
  skip_if_not_installed("lavaan")
  model <- "visual =~ x1+x2+x3; textual =~ x4+x5+x6; speed =~ x7+x8+x9;
            speed ~ visual; textual ~ visual"
  d <- lavaan::HolzingerSwineford1939
  fit <- lavaan::sem(model, data = d)
  expect_error(ci_sem_R2(fit), class = "dmar_argument_invalid")
  robust <- lavaan::sem(model, data = d, estimator = "MLR")
  expect_error(ci_sem_R2(robust, "speed"), class = "dmar_argument_invalid")
  scaled <- lavaan::sem(
    model,
    data = d,
    estimator = "ML",
    se = "standard",
    test = "satorra.bentler"
  )
  expect_error(ci_sem_R2(scaled, "speed"), class = "dmar_argument_invalid")
  unfitted <- lavaan::sem(model, data = d, optim.method = "none")
  expect_error(ci_sem_R2(unfitted, "speed"), class = "dmar_argument_invalid")
  tied <- lavaan::sem(
    sub(
      "speed ~ visual; textual ~ visual",
      "speed ~ b*visual; textual ~ b*visual",
      model
    ),
    data = d
  )
  expect_error(ci_sem_R2(tied, "speed"), "separately estimated")
  chain <- lavaan::sem(
    sub("textual ~ visual", "textual ~ speed", model),
    data = d
  )
  expect_error(ci_sem_R2(chain, "textual"), "exogenous latent predictors")
})

test_that(
  "a single zero-compatible slope profiles both signs and includes zero",
  {
    skip_if_not_installed("lavaan")
    d <- lavaan::HolzingerSwineford1939[paste0("x", c(1:3, 7:9))]
    S <- stats::cov(d)
    S[1:3, 4:6] <- S[4:6, 1:3] <- 0
    model <- "visual =~ x1+x2+x3; speed =~ x7+x8+x9; speed ~ visual"
    fit <- lavaan::sem(model, sample.cov = S, sample.nobs = nrow(d))
    x <- ci_sem_R2(fit)
    expect_identical(x$interval_status, "includes_zero")
    expect_equal(x$df_zero, 1L)
    expect_equal(x$ci_lower, 0)
    expect_true(x$ci_upper > 0 && x$ci_upper < 0.20)
  }
)

test_that(
  "signed one-predictor limits match the analytic normal correlation profile",
  {
    skip_if_not_installed("lavaan")
    # A just-identified, perfectly measured model reduces to the bivariate
    # normal correlation likelihood. Its signed profile has analytic limits.
    N <- 100L
    model <- "a =~ 1*x; b =~ 1*y; x ~~ 0*x; y ~~ 0*y; b ~ a"
    for (r in c(0.08, -0.5)) {
      S <- matrix(c(1, r, r, 1), 2L, dimnames = list(c("x", "y"), c("x", "y")))
      fit <- lavaan::sem(model, sample.cov = S, sample.nobs = N)
      x <- ci_sem_R2(fit)
      k <- (1 - r^2) * exp(stats::qchisq(0.95, 1) / N)
      ends <- (r + c(-1, 1) * sqrt(r^2 - (r^2 + k) * (1 - k))) / (r^2 + k)
      lower <- if (prod(ends) <= 0) 0 else min(ends^2)
      expect_equal(x$estimate, r^2, tolerance = 1e-6)
      expect_equal(x$ci_lower, lower, tolerance = 1e-6)
      # The constrained refits meet their nonlinear equality to about 1e-6
      # in R squared.
      expect_lt(abs(x$ci_upper - max(ends^2)), 2e-6)
    }
  }
)

test_that("fixed and free predictor variances match Gaussian profiles", {
  skip_if_not_installed("lavaan")
  # With error variances .20, the observed variances are .20 + sx^2 and
  # .20 + sy^2 and the covariance at latent R squared q is sqrt(q)*sx*sy.
  # Minimize the Gaussian negative log likelihood over sy alone for fixed
  # sx, and over both SDs for free sx. The numbers are the 95% LR crossings.
  S <- matrix(c(1, 0.4, 0.4, 1), 2L, dimnames = rep(list(c("x", "y")), 2L))
  model <- "X =~ 1*x; Y =~ 1*y; x ~~ .20*x; y ~~ .20*y; Y ~ X"
  models <- c(paste(model, "X ~~ .80*X", sep = "; "), model)
  lower <- c(0.1903426708066, 0.1894975133322)
  upper <- c(0.3122807208718, 0.3137747910448)
  for (i in seq_along(models)) {
    fit <- lavaan::sem(
      models[i], sample.cov = S, sample.nobs = 1000,
      sample.cov.rescale = FALSE
    )
    interval <- ci_sem_R2(fit)
    expect_identical(interval$interval_status, "interior")
    expect_equal(interval$estimate, 0.25, tolerance = 1e-6)
    expect_equal(interval$LR_zero, 174.3533871448, tolerance = 1e-6)
    expect_equal(interval$ci_lower, lower[i], tolerance = 1e-6)
    expect_equal(interval$ci_upper, upper[i], tolerance = 1e-6)
  }
})

test_that("a slope-only model evaluates each fully specified restriction", {
  skip_if_not_installed("lavaan")
  # With both structural variances fixed at .80, slope b gives observed
  # variances 1 and 1 + .80*b^2, covariance .80*b, and R squared b^2/(1+b^2).
  # Direct Gaussian ML and two scalar likelihood-ratio roots give the targets.
  S <- matrix(c(1, -0.4, -0.4, 1), 2L, dimnames = rep(list(c("x", "y")), 2L))
  fit <- lavaan::sem(
    "X =~ 1*x; Y =~ 1*y; x ~~ .20*x; y ~~ .20*y; Y ~ X;
     X ~~ .80*X; Y ~~ .80*Y",
    sample.cov = S, sample.nobs = 1000, sample.cov.rescale = FALSE
  )
  interval <- ci_sem_R2(fit)
  expect_identical(interval$interval_status, "interior")
  expect_equal(interval$estimate, 0.18561714134, tolerance = 1e-6)
  expect_equal(interval$LR_zero, 153.42154930, tolerance = 1e-6)
  expect_equal(interval$ci_lower, 0.13869358681, tolerance = 1e-6)
  expect_equal(interval$ci_upper, 0.23497577242, tolerance = 1e-6)
})

test_that(
  "FIML retains the fitted incomplete data and the labeled mean structure",
  {
    skip_if_not_installed("lavaan")
    model <- "visual =~ x1+x2+x3; textual =~ x4+x5+x6; speed =~ x7+x8+x9;
            speed ~ first*visual + textual"
    fit <- local({
      observations <- lavaan::HolzingerSwineford1939
      observations$x3[seq(1, 300, 6)] <- NA
      lavaan::sem(model, data = observations, missing = "fiml", std.lv = TRUE)
    })
    x <- ci_sem_R2(fit, "speed")
    # Independent marker-scaled fits from original syntax and raw observations.
    expect_equal(x$estimate, 0.21096890, tolerance = 1e-5)
    # The lower limit is the crossing of qchisq(.95, 2).
    expect_equal(x$ci_lower, 0.06532087, tolerance = 2e-5)
    expect_equal(x$ci_upper, 0.38447169, tolerance = 2e-5)
    expect_equal(x$LR_zero, 30.55818438, tolerance = 1e-5)
  }
)

test_that("the zero test requires identification of its measurement models", {
  skip_if_not_installed("lavaan")
  # The nonzero relationship identifies both two-indicator factors. Under
  # the joint null each separate two-indicator block is underidentified.
  L <- rbind(c(1, 0), c(0.8, 0), c(0, 1), c(0, 0.7))
  S <- L %*%
    matrix(c(1, 0.4, 0.4, 1), 2L) %*%
    t(L) +
    diag(c(0.4, 0.5, 0.3, 0.6))
  dimnames(S) <- rep(list(c("x1", "x2", "y1", "y2")), 2L)
  fit <- lavaan::sem(
    "a =~ x1+x2; b =~ y1+y2; b ~ a",
    sample.cov = S,
    sample.nobs = 500
  )
  expect_true(lavaan::lavInspect(fit, "converged"))
  expect_error(
    ci_sem_R2(fit),
    "R squared = 0 has singular information",
    class = "dmar_computation_failed"
  )
})

test_that("a weak-measurement upper endpoint agrees with direct Gaussian ML", {
  skip_if_not_installed("lavaan")
  # One simulated six-indicator study. Independent ML with standardized
  # latent variances, free loadings and positive indicator residual variances
  # put both likelihood-ratio crossings at the following interior endpoints.
  lower <- c(
    0.895960031388386,
    0.245699902459690,
    0.288645454471866,
    0.176270370049685,
    0.267457270219599,
    0.124453565958833,
    1.076877529562780,
    0.253080621945274,
    0.179204714419521,
    0.068444058296493,
    0.132692430552499,
    0.933437659036042,
    0.188894968844820,
    0.041554237262944,
    0.089217472420622,
    1.025112989670910,
    0.344290498774788,
    0.336161091706868,
    0.983127237245465,
    0.236397214613887,
    1.084329882303210
  )
  items <- c(paste0("x", 1:3), paste0("y", 1:3))
  S <- matrix(0, 6, 6, dimnames = list(items, items))
  S[lower.tri(S, diag = TRUE)] <- lower
  S[upper.tri(S)] <- t(S)[upper.tri(S)]
  model <- "X =~ x1 + x2 + x3; Y =~ y1 + y2 + y3; Y ~ X"
  fit <- lavaan::sem(
    model,
    sample.cov = S,
    sample.nobs = 160,
    sample.cov.rescale = FALSE
  )
  ci <- ci_sem_R2(fit)
  expect_identical(ci$interval_status, "interior")
  expect_equal(ci$estimate, 0.2590114, tolerance = 2e-6)
  expect_lt(abs(ci$ci_lower - 0.06140331), 2e-6)
  expect_equal(ci$ci_upper, 0.5557566, tolerance = 2e-6)
})

test_that(
  "a barely rejected zero has a verified, strictly positive lower endpoint",
  {
    skip_if_not_installed("lavaan")
    N <- 140L
    cutoff <- stats::qchisq(0.95, 1L)
    r <- sqrt(-expm1(-(cutoff + 0.006) / N))
    S <- matrix(c(1, r, r, 1), 2, dimnames = list(c("x", "y"), c("x", "y")))
    model <- "a =~ 1*x; b =~ 1*y; x ~~ 0*x; y ~~ 0*y; b ~ a"
    fit <- lavaan::sem(model, sample.cov = S, sample.nobs = N)
    x <- ci_sem_R2(fit)
    k <- (1 - r^2) * exp(cutoff / N)
    ends <- (r + c(-1, 1) * sqrt(r^2 - (r^2 + k) * (1 - k))) / (r^2 + k)
    expect_identical(x$interval_status, "interior")
    expect_gt(x$ci_lower, 0)
    expect_lt(x$ci_lower, x$estimate * 0.0001)
    expect_lt(abs(x$ci_lower / ends[1L]^2 - 1), 0.02)
    # The constrained refits meet their nonlinear equality to about 1e-6 in
    # R squared.
    expect_lt(abs(x$ci_upper - ends[2L]^2), 2e-6)
  }
)

test_that(
  "weak-measurement profiles distinguish interior crossings from boundary fits",
  {
    skip_if_not_installed("lavaan")
    # Independent simulated samples, each of size 160. Independent direct normal
    # ML
    # profiled six loadings and six nonnegative indicator variances at fixed
    # signed correlation. The alternative starts and both sides of each interior
    # crossing agreed on the two ordinary intervals.
    covariances <- utils::read.csv(test_path(
      "fixtures",
      "sem_R2_profile_covariances.csv"
    ))
    model <- "X =~ x1 + x2 + x3; Y =~ y1 + y2 + y3; Y ~ X"
    fit_case <- function(which_case) {
      rows <- covariances[covariances$case == which_case, ]
      S <- as.matrix(rows[rows$item])
      rownames(S) <- rows$item
      lavaan::sem(
        model,
        sample.cov = S,
        sample.nobs = 160L,
        sample.cov.rescale = FALSE
      )
    }
    ordinary <- ci_sem_R2(fit_case("regular"))
    near_one <- ci_sem_R2(fit_case("near_one"))
    expect_equal(
      c(ordinary$ci_lower, ordinary$ci_upper),
      c(0.153874511, 0.756824276),
      tolerance = 2e-6
    )
    expect_equal(
      c(near_one$ci_lower, near_one$ci_upper),
      c(0.017581493, 0.994485102),
      tolerance = 2e-6
    )
    # A constrained fit between the unrestricted fit and the lower crossing
    # can fail despite an identified crossing accessible from zero.
    from_zero <- ci_sem_R2(fit_case("lower_from_zero"))
    expect_equal(
      c(from_zero$ci_lower, from_zero$ci_upper),
      c(0.001495367, 0.504738380),
      tolerance = 2e-6
    )
    # At R squared = 1, LR = 2.265985 is still inside the 95% likelihood set.
    upper_boundary <- ci_sem_R2(fit_case("upper_boundary"))
    expect_identical(upper_boundary$interval_status, "reaches_one")
    expect_equal(upper_boundary$ci_lower, 0.308475098, tolerance = 2e-6)
    expect_identical(upper_boundary$ci_upper, 1)
    expect_true(is.na(upper_boundary$variance_at_zero))
    # The lower crossing of the constrained likelihood over nonnegative
    # variances has theta_y1 exactly zero with an active one-sided derivative.
    measurement_boundary <- ci_sem_R2(fit_case("measurement_boundary"))
    expect_identical(measurement_boundary$interval_status, "interior")
    expect_equal(
      c(measurement_boundary$ci_lower, measurement_boundary$ci_upper),
      c(0.036230552, 0.418981416),
      tolerance = 2e-6
    )
    expect_identical(measurement_boundary$variance_at_zero, "lower: y1")
    expect_true(is.na(ordinary$variance_at_zero))
  }
)
