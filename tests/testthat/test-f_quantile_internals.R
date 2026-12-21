# The central F quantile of R/f_quantile_internals.R, and the intervals and
# plans that take their F quantiles from it. stats::qf() switches to a chi
# square formula beyond 4e5 degrees of freedom, so the reference here is a
# root of pf(), which calls pbeta() at every finite df; it does not use
# qbeta(), so it checks .qf_exact() independently.

qf_by_root <- function(p, df1, df2, lower_tail = TRUE) {
  f <- function(x) stats::pf(x, df1, df2, lower.tail = lower_tail) - p
  start <- stats::qf(p, df1, df2, lower.tail = lower_tail)
  stats::uniroot(f, c(start/2, 2*start),
    tol = 1e-14*start, extendInt = if (lower_tail) "upX" else "downX"
  )[["root"]]
}

value_of <- function(x, row) x$value[match(row, x$term)]

test_that(".qf_exact() is qf() up to 4e5 df and when either df is infinite", {
  q <- DMAR:::.qf_exact
  p <- c(1e-8, 0.025, 0.5, 0.975)
  dfs <- c(0.3, 1, 2, 5, 30, 1e3, 1e5, 4e5)
  for (df1 in dfs) {
    for (df2 in dfs) {
      for (lower_tail in c(TRUE, FALSE)) {
        expect_identical(
          q(p, df1, df2, lower_tail = lower_tail),
          stats::qf(p, df1, df2, lower.tail = lower_tail)
        )
      }
    }
  }
  expect_identical(q(p, 1e6, Inf), stats::qf(p, 1e6, Inf))
  expect_identical(q(p, Inf, 1e6), stats::qf(p, Inf, 1e6))
})

test_that(".qf_exact() inverts pf() beyond 4e5 degrees of freedom", {
  q <- DMAR:::.qf_exact
  p <- c(1e-10, 1e-4, 0.025, 0.5, 0.975, 0.9999)
  dfs <- c(1, 3, 10, 100, 1e4, 1e5, 400001, 6e5, 1e6, 1e7, 1e8)
  grid <- expand.grid(df1 = dfs, df2 = dfs)
  grid <- grid[pmax(grid$df1, grid$df2) > 4e5, ]
  for (i in seq_len(nrow(grid))) {
    df1 <- grid$df1[i]
    df2 <- grid$df2[i]
    for (lower_tail in c(TRUE, FALSE)) {
      x <- q(p, df1, df2, lower_tail = lower_tail)
      tail <- stats::pf(x, df1, df2, lower.tail = lower_tail)
      expect_lt(max(abs(tail/p - 1)), 1e-10)
    }
  }
  expect_equal(q(0.975, 150000, 6e5), qf_by_root(0.975, 150000, 6e5),
    tolerance = 1e-12
  )
  expect_equal(q(0.025, 150000, 6e5, lower_tail = FALSE),
    qf_by_root(0.025, 150000, 6e5, lower_tail = FALSE),
    tolerance = 1e-12
  )
  # Nothing jumps at the switch: one more denominator df moves the quantile
  # by about 2.5e-9.
  for (prob in c(0.025, 0.975)) {
    expect_lt(abs(q(prob, 1e5, 400001) - q(prob, 1e5, 4e5)), 1e-7)
  }
})

test_that(".qf_exact() keeps qf()'s edges, recycling, and attributes", {
  q <- DMAR:::.qf_exact
  expect_identical(q(c(0, 1), 5e5, 2e6), c(0, Inf))
  expect_identical(q(c(0, 1), 5e5, 2e6, lower_tail = FALSE), c(Inf, 0))
  expect_identical(q(c(0, 1), 2e6, 5e5), c(0, Inf))
  expect_identical(q(c(0, 1), 2e6, 5e5, lower_tail = FALSE), c(Inf, 0))
  expect_true(is.na(q(NA_real_, 5e5, 2e6)))
  expect_identical(q(numeric(0), 5e5, 2e6), numeric(0))
  expect_identical(
    q(0.975, c(1e5, 1e6), 4e6),
    c(q(0.975, 1e5, 4e6), q(0.975, 1e6, 4e6))
  )
  m <- matrix(c(0.1, 0.5, 0.9, 0.975), 2L)
  expect_identical(dim(q(m, 1e6, 4e6)), c(2L, 2L))
  expect_identical(q(m, 1e6, 4e6)[2L, 2L], q(0.975, 1e6, 4e6))
})

test_that("every central F quantile in DMAR comes from .qf_exact()", {
  # A call of qf() without a noncentrality, which switches to a chi square
  # formula beyond 4e5 degrees of freedom; a noncentral call names its ncp.
  central_qf <- function(e) {
    found <- character(0)
    if (is.call(e)) {
      head <- e[[1L]]
      if ((identical(head, quote(qf)) || identical(head, quote(stats::qf))) &&
            !("ncp" %in% names(e))) {
        found <- deparse1(e)
      }
    }
    if (is.call(e) || is.pairlist(e)) {
      for (i in seq_along(e)) {
        if (is.call(e[[i]]) || is.pairlist(e[[i]])) {
          found <- c(found, central_qf(e[[i]]))
        }
      }
    }
    found
  }
  ns <- asNamespace("DMAR")
  hits <- character(0)
  for (name in setdiff(ls(ns, all.names = TRUE), ".qf_exact")) {
    f <- get(name, envir = ns)
    if (is.function(f) && !is.primitive(f)) {
      calls <- c(central_qf(formals(f)), central_qf(body(f)))
      if (length(calls) > 0L) {
        hits <- c(hits, paste0(name, ": ", calls))
      }
    }
  }
  expect_identical(hits, character(0))
})

test_that("Feldt's interval holds its level past 400,000 degrees of freedom", {
  # Five parallel items with alpha .80; (N - 1)(J - 1) passes 4e5 at
  # N = 100,002.
  S <- matrix(4/9, 5L, 5L)
  diag(S) <- 1
  limits <- function(r) {
    c(value_of(r, "estimate"), value_of(r, "ci_lower"), value_of(r, "ci_upper"))
  }
  for (N in c(100001, 100002, 150001, 1000001)) {
    x <- limits(reliability_alpha(S = S, N = N, ci_method = "feldt"))
    df1 <- N - 1
    df2 <- 4*df1
    expect_equal(
      stats::pf((1 - x[2L])/(1 - x[1L]), df1, df2, lower.tail = FALSE),
      0.025,
      tolerance = 1e-10
    )
    expect_equal(stats::pf((1 - x[3L])/(1 - x[1L]), df1, df2), 0.025,
      tolerance = 1e-10
    )
  }
  # Below the switch the limits are those of qf() itself.
  x <- limits(reliability_alpha(S = S, N = 100001, ci_method = "feldt"))
  expect_identical(
    x[2L],
    1 - (1 - x[1L])*stats::qf(0.025, 1e5, 4e5, lower.tail = FALSE)
  )
  x <- limits(reliability_alpha(S = S, N = 150001, ci_method = "feldt"))
  expect_equal(x[2:3], c(0.798395234530, 0.801595854889), tolerance = 1e-10)

  # The Feldt default of reliability_kr20(), on 0/1 items.
  set.seed(113)
  N <- 150001
  theta <- stats::rnorm(N)
  items <- vapply(c(-1, -0.5, 0, 0.5, 1),
    function(b) as.integer(theta + stats::rnorm(N) > b),
    integer(N)
  )
  x <- limits(reliability_kr20(items))
  expect_equal(
    stats::pf((1 - x[2L])/(1 - x[1L]), N - 1, 4*(N - 1), lower.tail = FALSE),
    0.025,
    tolerance = 1e-10
  )
  expect_equal(stats::pf((1 - x[3L])/(1 - x[1L]), N - 1, 4*(N - 1)), 0.025,
    tolerance = 1e-10
  )

  skip_if_not_installed("lavaan")
  x <- limits(reliability_omega(
    S = S, N = 150001, ci_method = "feldt", denominator = "model_implied"
  ))
  expect_equal(
    stats::pf((1 - x[2L])/(1 - x[1L]), 150000, 6e5, lower.tail = FALSE),
    0.025,
    tolerance = 1e-10
  )
  expect_equal(stats::pf((1 - x[3L])/(1 - x[1L]), 150000, 6e5), 0.025,
    tolerance = 1e-10
  )
})

test_that("icc() limits hold their level beyond 400,000 degrees of freedom", {
  # Raters with no systematic difference, so that the Satterthwaite df of
  # ICC(2,1) is near (n - 1)(k - 1) and also past 4e5.
  set.seed(113)
  n <- 150001
  k <- 5
  x <- stats::rnorm(n) + matrix(stats::rnorm(n*k), n, k)
  types <- c("ICC(1,1)", "ICC(1,k)", "ICC(2,1)", "ICC(2,k)", "ICC(3,1)",
             "ICC(3,k)")
  out <- icc(x, type = types)
  row <- function(type) out[out$type == type, ]
  grand <- mean(x)
  ss_total <- sum((x - grand)^2)
  ms_R <- k*sum((rowMeans(x) - grand)^2)/(n - 1)
  ms_C <- n*sum((colMeans(x) - grand)^2)/(k - 1)
  ms_E <- (ss_total - (n - 1)*ms_R - (k - 1)*ms_C)/((n - 1)*(k - 1))
  # Each limit is an F quantile carried through the limit's formula; the
  # quantile is recovered from the limit and its tail is checked.
  upper_tail <- function(f, df1, df2) {
    stats::pf(f, df1, df2, lower.tail = FALSE)
  }
  for (type in c("ICC(1,1)", "ICC(3,1)", "ICC(1,k)", "ICC(3,k)")) {
    r <- row(type)
    F_L <- if (endsWith(type, "1)")) {
      (1 + (k - 1)*r$ci_lower)/(1 - r$ci_lower)
    } else {
      1/(1 - r$ci_lower)
    }
    F_U <- if (endsWith(type, "1)")) {
      (1 + (k - 1)*r$ci_upper)/(1 - r$ci_upper)
    } else {
      1/(1 - r$ci_upper)
    }
    expect_equal(upper_tail(r$F_value/F_L, r$df_1, r$df_2), 0.025,
      tolerance = 1e-7
    )
    expect_equal(upper_tail(F_U/r$F_value, r$df_2, r$df_1), 0.025,
      tolerance = 1e-7
    )
  }
  # ICC(2,1): Shrout and Fleiss's (1979) Satterthwaite df v for the error
  # term, with the F quantiles solved from the two limits.
  r <- row("ICC(2,1)")
  rho <- r$value
  Fj <- ms_C/ms_E
  v <- (k - 1)*(n - 1)*(k*rho*Fj + n*(1 + (k - 1)*rho) - k*rho)^2/
    ((n - 1)*(k^2)*(rho^2)*(Fj^2) + (n*(1 + (k - 1)*rho) - k*rho)^2)
  expect_gt(v, 4e5)
  A <- k*ms_C + (k*n - k - n)*ms_E
  F_L <- n*ms_R*(1 - r$ci_lower)/(r$ci_lower*A + n*ms_E)
  F_U <- (r$ci_upper*A + n*ms_E)/(n*ms_R*(1 - r$ci_upper))
  expect_equal(upper_tail(F_L, n - 1, v), 0.025, tolerance = 1e-7)
  expect_equal(upper_tail(F_U, v, n - 1), 0.025, tolerance = 1e-7)
  average <- row("ICC(2,k)")
  expect_equal(
    c(average$ci_lower, average$ci_upper),
    k*c(r$ci_lower, r$ci_upper)/(1 + (k - 1)*c(r$ci_lower, r$ci_upper))
  )
})

test_that("ss_power_alpha() and ss_power_icc() plan with exact F quantiles", {
  # Power of the one-sided .05 test against a true value, with the exact
  # critical value; the planned N is the first with power .85.
  exact_power <- function(n, true, null, k, measure) {
    df1 <- n - 1
    df2 <- if (measure == "icc") n*(k - 1) else df1*(k - 1)
    scale <- function(r) {
      if (measure == "icc") (1 + (k - 1)*r)/(1 - r) else 1/(1 - r)
    }
    critical <- qf_by_root(0.05, df1, df2, lower_tail = FALSE)
    stats::pf(critical*scale(null)/scale(true), df1, df2, lower.tail = FALSE)
  }
  plan <- ss_power_alpha(0.802, 0.800, 5, desired_power = 0.85)
  N <- value_of(plan, "necessary_N")
  expect_equal(N, 177858)
  expect_equal(value_of(plan, "actual_power"),
    exact_power(N, 0.802, 0.800, 5, "alpha"),
    tolerance = 1e-8
  )
  expect_gte(exact_power(N, 0.802, 0.800, 5, "alpha"), 0.85)
  expect_lt(exact_power(N - 1, 0.802, 0.800, 5, "alpha"), 0.85)
  expect_equal(
    value_of(ss_power_alpha(0.8, 0.8, 5, specified_N = N), "actual_power"),
    0.05,
    tolerance = 1e-10
  )

  plan <- ss_power_icc(0.602, 0.600, 5, desired_power = 0.85)
  N <- value_of(plan, "necessary_N")
  expect_equal(N, 331442)
  expect_equal(value_of(plan, "actual_power"),
    exact_power(N, 0.602, 0.600, 5, "icc"),
    tolerance = 1e-8
  )
  expect_gte(exact_power(N, 0.602, 0.600, 5, "icc"), 0.85)
  expect_lt(exact_power(N - 1, 0.602, 0.600, 5, "icc"), 0.85)
  expect_equal(
    value_of(ss_power_icc(0.6, 0.6, 5, specified_N = N), "actual_power"),
    0.05,
    tolerance = 1e-10
  )
})

test_that("cv_f(), cv_bonferroni_f(), and convert_chisq_F() are exact there", {
  cv <- cv_f(
    df_numerator = 5e5, df_denominator = 1e6,
    alpha_lower = 0.025, alpha_upper = 0.025
  )
  expect_equal(stats::pf(cv$value, 5e5, 1e6), c(0.025, 0.975),
    tolerance = 1e-10
  )
  cv <- cv_bonferroni_f(
    df_denominator = 1e6, n_comparisons = 2, df_numerator = 5e5
  )
  expect_equal(stats::pf(cv$value, 5e5, 1e6, lower.tail = FALSE), 0.025,
    tolerance = 1e-10
  )
  f <- value_of(
    convert_chisq_F(chisq = 501000, df = 5e5, df_denominator = 1e6),
    "F_from_chi_square"
  )
  expect_equal(
    stats::pf(f, 5e5, 1e6, lower.tail = FALSE),
    stats::pchisq(501000, 5e5, lower.tail = FALSE),
    tolerance = 1e-10
  )
})

test_that("variance_components_mls() does not jump at 400,000 within df", {
  # 200,001 groups of 3 give 400,002 within df; the limits move smoothly
  # with the df, by about 1e-8 here.
  at <- function(df_within) {
    variance_components_mls(
      ms_between = 2.5, ms_within = 1, df_between = 2e5,
      df_within = df_within, n_per_group = 3
    )$value
  }
  expect_equal(at(400002), at(4e5), tolerance = 1e-7)
})
