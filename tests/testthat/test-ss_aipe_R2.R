## ss_aipe_R2() -- sample size planning for the squared multiple correlation.

test_that(
  "ss_aipe_R2() returns a tidy data.frame with a positive necessary_N",
  {
    # Shape and monotonicity grids run locally; numerical anchors stay on CRAN.
    skip_on_cran()
    res <- suppressWarnings(ss_aipe_R2(
      true_R2 = 0.30, width = 0.20, p = 5, method = "analytic"
    ))
    expect_s3_class(res, "data.frame")
    expect_named(res, c("term", "value", "conf_level", "result_id"))
    expect_true("necessary_N" %in% res$term)
    expect_gt(res$value[res$term == "necessary_N"], 0)
  }
)

test_that("ss_aipe_R2() requires more N for tighter target widths", {
  # Shape and monotonicity grids run locally; numerical anchors stay on CRAN.
  skip_on_cran()
  wide <- suppressWarnings(ss_aipe_R2(
    0.30, width = 0.30, p = 5, method = "analytic"
  )$value[1])
  tight <- suppressWarnings(ss_aipe_R2(
    0.30, width = 0.10, p = 5, method = "analytic"
  )$value[1])
  expect_gt(tight, wide)
})

test_that("ss_aipe_R2() requires more N for more predictors at the same R^2", {
  # Extended shape and boundary checks run in the full local suite.
  skip_on_cran()
  few <- suppressWarnings(ss_aipe_R2(
    0.30, width = 0.20, p = 2, method = "analytic"
  )$value[1])
  many <- suppressWarnings(ss_aipe_R2(
    0.30, width = 0.20, p = 10, method = "analytic"
  )$value[1])
  expect_gt(many, few)
})

test_that("ss_aipe_R2() accepts assurance > 0.5 and bumps N", {
  # Extended shape and boundary checks run in the full local suite.
  skip_on_cran()
  no_assurance <- suppressWarnings(ss_aipe_R2(
    0.30, width = 0.20, p = 5, method = "analytic"
  )$value[1])
  with_85 <- suppressWarnings(ss_aipe_R2(
    0.30, width = 0.20, p = 5, assurance = 0.85, method = "analytic"
  )$value[1])
  expect_gte(with_85, no_assurance)
})

test_that(
  base::paste0(
    "ss_aipe_R2() with assurance returns a plan when the one-sided lower ",
    "limit is 0"
  ),
  {
    # A small population R2: the one-sided lower limit the procedure uses
    # is 0, and no grid value has an expected R2 that low, so the search
    # has no grid point below the limit to bracket optimize(). Eight
    # conditions with reference sample sizes.
    #
    # What these values check, and what they do not. They show that the
    # search returns a plan. They are not a check of the value the search
    # uses for the missing end point: the first, second, and fourth sample
    # sizes are the same when the missing lower end is set to the other end
    # of the grid, to .5, or to .999, and when the upper end is always the
    # nearest grid value or always .999, but the third is 149 when the
    # missing lower end is set to any of those three values.
    N <- function(R2, p, w, a) {
      suppressWarnings(
        ss_aipe_R2(
          true_R2 = R2, p = p, width = w, assurance = a, method = "analytic"
        )
      )[["value"]][1]
    }
    expect_equal(N(0.03, 1, 0.2, 0.90), 113)
    expect_equal(N(0.05, 4, 0.2, 0.90), 131)
    expect_equal(N(0.03, 1, 0.2, 0.99), 204)
    expect_equal(N(0.03, 4, 0.2, 0.90), 111)
  }
)

test_that(
  base::paste0(
    "ss_aipe_R2() with assurance returns the reference sample sizes of five ",
    "further conditions"
  ),
  {
    skip_on_cran()
    N <- function(R2, p, w, a) {
      suppressWarnings(
        ss_aipe_R2(
          true_R2 = R2, p = p, width = w, assurance = a, method = "analytic"
        )
      )[["value"]][1]
    }
    expect_equal(N(0.10, 10, 0.2, 0.90), 173)
    expect_equal(N(0.05, 4, 0.2, 0.99), 169)
    expect_equal(N(0.05, 1, 0.2, 0.99), 166)
    expect_equal(N(0.05, 10, 0.2, 0.90), 107)
    expect_equal(N(0.03, 4, 0.2, 0.99), 152)
  }
)

test_that("ss_aipe_R2() assurance plans reproduce the reference grid", {
  skip_on_cran()
  # A grid of 22 randomly selected planning conditions with reference sample
  # sizes.
  pinned <- rbind(
    c(0.20, 10, 0.1, 0.99, 880), c(0.70, 4, 0.2, 0.90, 139), c(
      0.03, 1, 0.1,
      0.90, 327
    ),
    c(0.70, 4, 0.2, 0.99, 160), c(0.50, 4, 0.1, 0.90, 821), c(
      0.10, 4, 0.1,
      0.99, 680
    ),
    c(0.10, 1, 0.1, 0.99, 679), c(0.30, 4, 0.2, 0.99, 230), c(
      0.30, 10, 0.1,
      0.90, 922
    ),
    c(0.50, 1, 0.1, 0.99, 846), c(0.70, 1, 0.1, 0.90, 457), c(
      0.70, 1, 0.2,
      0.99, 155
    ),
    c(0.30, 4, 0.2, 0.90, 229), c(0.90, 1, 0.2, 0.99, 52), c(
      0.30, 10, 0.2,
      0.99, 239
    ),
    c(0.20, 10, 0.2, 0.90, 226), c(0.10, 4, 0.2, 0.90, 172), c(
      0.50, 10, 0.1,
      0.99, 863
    ),
    c(0.50, 4, 0.2, 0.90, 218), c(0.20, 10, 0.1, 0.90, 846), c(
      0.20, 1, 0.2,
      0.90, 217
    ),
    c(0.20, 1, 0.2, 0.99, 225)
  )
  for (i in seq_len(nrow(pinned))) {
    a <- pinned[i, ]
    n <- suppressWarnings(ss_aipe_R2(
      true_R2 = a[1], p = a[2],
      width = a[3], assurance = a[4], method = "analytic"
    ))$value[1]
    expect_equal(n, a[5], info = paste(a[1:4], collapse = " "))
  }
})

test_that("an abbreviated which_width plans for the width it stands for", {
  skip_on_cran()
  # Match an abbreviation to its canonical width before choosing the search.
  plan <- function(w) {
    suppressWarnings(ss_aipe_R2(
      true_R2 = 0.5, width = 0.15, which_width = w, p = 5,
      random_predictors = FALSE, method = "analytic"
    ))[["value"]]
  }
  expect_identical(plan("Full"), 264)
  expect_identical(plan("Lower"), 117)
  expect_identical(plan("Upper"), 13)
  for (w in c("F", "Fu")) expect_identical(plan(w), 264)
  for (w in c("L", "Lo", "Low")) expect_identical(plan(w), 117)
  for (w in c("U", "Up", "Upp")) expect_identical(plan(w), 13)
  for (w in list("", NA_character_, "full", "x", 1, c("Full", "Lower"))) {
    e <- tryCatch(plan(w), error = function(e) e)
    expect_s3_class(e, "dmar_argument_invalid")
    expect_identical(e$arg, "which_width")
  }
})

test_that("assurance with a half-width is refused, naming both arguments", {
  skip_on_cran()
  # The assurance step is for the full width. For the distance to one limit
  # it does not deliver the probability asked for, so the combination is
  # refused before the search starts, with either kind of predictors and
  # for an abbreviated which_width.
  for (w in c("Lower", "L", "Upper", "Up")) {
    for (random in c(TRUE, FALSE)) {
      e <- tryCatch(
        ss_aipe_R2(
          true_R2 = 0.30, width = 0.10, p = 3, which_width = w,
          assurance = 0.80, random_predictors = random
        ),
        error = function(e) e
      )
      expect_s3_class(e, "dmar_argument_invalid")
      expect_identical(e$arg, c("assurance", "which_width"))
      expect_match(
        conditionMessage(e),
        "can be used only with which_width = \"Full\""
      )
      expect_match(
        conditionMessage(e),
        if (startsWith(w, "L")) "which_width = \"Lower\"" else
          "which_width = \"Upper\""
      )
      # The message does not send the reader to the half-width plan.
      expect_no_match(conditionMessage(e), "without 'assurance'")
    }
  }
  # Each half-width is planned without assurance, and the full width with it.
  plan <- function(...) {
    suppressWarnings(
      ss_aipe_R2(true_R2 = 0.30, width = 0.10, p = 3, method = "analytic", ...)
    )[["value"]]
  }
  expect_identical(plan(which_width = "Lower"), 253)
  expect_identical(plan(which_width = "Upper"), 198)
  expect_identical(plan(which_width = "Full", assurance = 0.80), 910)
})

test_that(
  base::paste0(
    "a half-width plan is the smallest N from which the distance stays ",
    "within the width"
  ),
  {
    skip_on_cran()
    # The distance from the upper limit to the
    # expected sample R2 is .043 at N = 23, where the search begins, is
    # larger than .05 at every N from 27 to 201, and the plan is 202.
    plan <- suppressWarnings(
      ss_aipe_R2(
        true_R2 = 0.70, width = 0.05, p = 10, which_width = "Upper",
        method = "analytic"
      )
    )
    expect_identical(plan$value, 202)
    distance <- function(N) {
      e <- expected_R2(true_R2 = 0.70, N = N, p = 10)[["value"]][1]
      ci <- suppressWarnings(ci_R2(R2 = e, N = N, p = 10))
      ci[["value"]][ci[["term"]] == "ci_upper"] - e
    }
    expect_identical(round(distance(23), 3), 0.043)
    expect_lte(distance(26), 0.05)
    for (N in c(27:60, 100, 150, 201)) expect_gt(distance(N), 0.05)
    expect_gt(distance(56), 0.06)
    for (N in c(202:230, 300, 1000, 5000)) expect_lte(distance(N), 0.05)

    # The same distance from the distribution of the sample R2 with random
    # predictors itself, in base R alone: given the predictors the F statistic
    # is noncentral F with noncentrality rho2 / (1 - rho2) times a chi square
    # on N - 1 degrees of freedom. (ci_R2() computes the same distribution as
    # a negative binomial mixture of beta distributions.)
    expected <- function(rho2, N, p) {
      k <- 0:3000
      1 - ((N - p - 1)/(N - 1))*(1 - rho2)*
        sum(exp(lgamma(1 + k) + lgamma((N + 1)/2) - lgamma((N + 1)/2 + k) +
                  k*log(rho2)))
    }
    cdf_random <- function(R2, rho2, N, p) {
      F_obs <- (R2/p)/((1 - R2)/(N - p - 1))
      stats::integrate(
        function(u) {
          stats::pf(F_obs, p, N - p - 1, ncp = (rho2/(1 - rho2))*u)*
            stats::dchisq(u, N - 1)
        },
        stats::qchisq(1e-12, N - 1), stats::qchisq(1 - 1e-12, N - 1),
        rel.tol = 1e-10, subdivisions = 500L
      )[["value"]]
    }
    exact_distance <- function(rho2, N, p) {
      e <- expected(rho2, N, p)
      stats::uniroot(function(r) cdf_random(e, r, N, p) - 0.025,
        c(e, 1 - 1e-9),
        tol = 1e-10
      )[["root"]] - e
    }
    expect_gt(exact_distance(0.70, 201, 10), 0.05)
    expect_lte(exact_distance(0.70, 202, 10), 0.05)
    expect_gt(exact_distance(0.70, 35, 5), 0.10)
    expect_lte(exact_distance(0.70, 36, 5), 0.10)
    # Two more plans with random predictors that lie above a first sample
    # size that meets the target. (For the second the distance at N = 33 is
    # .1503.)
    expect_gt(exact_distance(0.50, 33, 5), 0.15)
    expect_lte(exact_distance(0.50, 34, 5), 0.15)
    plan_upper <- function(R2, p, w, ...) {
      suppressWarnings(ss_aipe_R2(
        true_R2 = R2, width = w, p = p, which_width = "Upper",
        method = "analytic", ...
      ))[["value"]]
    }
    expect_identical(plan_upper(0.70, 5, 0.10), 36)
    expect_identical(plan_upper(0.50, 5, 0.15), 34)
  }
)

test_that(
  base::paste0(
    "half-width plans with fixed predictors are those of the noncentral F ",
    "in base R"
  ),
  {
    skip_on_cran()
    # Base R alone: the expected sample R2 from the series of
    # 2F1(1, 1; (N + 1) / 2; rho2), and the 95 percent limits from the
    # noncentral F distribution by uniroot(). The plan is one more than the
    # largest N from 2p + 3 to 500 at which the distance from the expected
    # sample R2 to the limit is larger than the width, and 2p + 3 when there
    # is none; the distance is also within the width at four larger N.
    expected <- function(rho2, N, p) {
      k <- 0:3000
      1 - ((N - p - 1)/(N - 1))*(1 - rho2)*
        sum(exp(lgamma(1 + k) + lgamma((N + 1)/2) - lgamma((N + 1)/2 + k) +
                  k*log(rho2)))
    }
    limit <- function(R2, N, p, prob) {
      F_obs <- (R2/p)/((1 - R2)/(N - p - 1))
      f <- function(ncp) stats::pf(F_obs, p, N - p - 1, ncp = ncp) - prob
      if (f(0) <= 0) {
        return(0)
      }
      ncp <- stats::uniroot(f, c(0, 20*N), tol = 1e-10)[["root"]]
      ncp/(ncp + N)
    }
    distance <- function(side, rho2, N, p) {
      e <- expected(rho2, N, p)
      if (side == "Upper") limit(e, N, p, 0.025) - e else e - limit(
        e, N, p,
        0.975
      )
    }
    # which_width, true_R2, p, width, the plan, and the first N from 2p + 3
    # at which the distance is within the width. In the first six that first
    # N is 2p + 3 and larger sample sizes miss the target, so the plan is
    # above it; in the others no larger N misses and it is the plan.
    cases <- data.frame(
      side = c(rep("Upper", 9), rep("Lower", 3)),
      rho2 = c(
        0.30, 0.50, 0.70, 0.10, 0.50, 0.30, 0.10, 0.50, 0.70, 0.30, 0.50,
        0.70
      ),
      p = c(5, 5, 5, 10, 10, 10, 3, 5, 10, 5, 10, 3),
      width = c(
        0.10, 0.10, 0.05, 0.05, 0.05, 0.05, 0.10, 0.15, 0.05, 0.10, 0.15,
        0.05
      ),
      plan = c(107, 44, 123, 216, 279, 449, 117, 13, 23, 265, 148, 351),
      first = c(13, 13, 13, 23, 23, 23, 117, 13, 23, 265, 148, 351)
    )
    for (i in seq_len(nrow(cases))) {
      g <- cases[i, ]
      info <- paste(g$side, g$rho2, g$p, g$width)
      Ns <- as.numeric((2*g$p + 3):500)
      d <- vapply(
        Ns, function(N) distance(g[["side"]], g[["rho2"]], N, g[["p"]]),
        numeric(1)
      )
      far <- vapply(
        c(1000, 2500, 10000, 50000),
        function(N) distance(g[["side"]], g[["rho2"]], N, g[["p"]]), numeric(1)
      )
      expect_true(all(far <= g$width), info = info)
      expect_identical(Ns[which(d <= g$width)[1L]], g$first, info = info)
      expect_identical(
        if (any(d > g$width)) max(Ns[d > g$width]) + 1 else 2*g$p + 3,
        g$plan,
        info = info
      )
      expect_identical(suppressWarnings(ss_aipe_R2(
        true_R2 = g$rho2, width = g$width, p = g$p, which_width = g$side,
        random_predictors = FALSE, method = "analytic"
      ))$value, g$plan, info = info)
    }
  }
)

test_that(
  base::paste0(
    "a half-width plan is the first N that meets the target when no larger ",
    "N misses it"
  ),
  {
    skip_on_cran()
    # Plans at which the distance is within the width from the first N of
    # an upward search from 2p + 3 that meets the target: which_width, random
    # predictors (1) or fixed (0), conf_level, true_R2, p, width, and the
    # plan.
    pinned <- list(
      list("Lower", 1, 0.95, 0.10, 3, 0.05, 486), list(
        "Lower", 1, 0.95, 0.30, 3,
        0.10, 253
      ),
      list("Lower", 1, 0.95, 0.50, 5, 0.15, 129), list(
        "Lower", 1, 0.95, 0.70, 10,
        0.10, 180
      ),
      list("Lower", 1, 0.95, 0.30, 10, 0.05, 1150), list(
        "Lower", 0, 0.95, 0.10,
        3, 0.05, 479
      ),
      list("Lower", 1, 0.99, 0.50, 5, 0.10, 410), list(
        "Lower", 0, 0.90, 0.90, 2,
        0.05, 54
      ),
      list("Lower", 1, 0.95, 0.05, 20, 0.20, 128), list(
        "Upper", 1, 0.95, 0.10, 3,
        0.05, 526
      ),
      list("Upper", 1, 0.95, 0.30, 5, 0.10, 170), list(
        "Upper", 1, 0.95, 0.50, 3,
        0.15, 55
      ),
      list("Upper", 1, 0.95, 0.70, 3, 0.05, 306), list(
        "Upper", 1, 0.95, 0.30, 10,
        0.15, 23
      ),
      list("Upper", 1, 0.95, 0.10, 10, 0.05, 289), list(
        "Upper", 0, 0.95, 0.30, 3,
        0.05, 670
      ),
      list("Upper", 0, 0.95, 0.50, 3, 0.15, 9), list(
        "Upper", 1, 0.90, 0.30, 8,
        0.10, 19
      ),
      list("Upper", 0, 0.99, 0.50, 1, 0.10, 188), list(
        "Upper", 0, 0.90, 0.90, 15,
        0.03, 33
      )
    )
    for (a in pinned) {
      n <- suppressWarnings(ss_aipe_R2(
        true_R2 = a[[4]], width = a[[6]], p = a[[5]], which_width = a[[1]],
        conf_level = a[[3]], random_predictors = a[[2]] == 1,
        method = "analytic"
      ))$value
      expect_identical(n, a[[7]], info = paste(unlist(a[1:6]), collapse = " "))
    }
  }
)

test_that(
  base::paste0(
    "the distance is within the width at a half-width plan and beyond it, ",
    "and not just below it"
  ),
  {
    skip_on_cran()
    # For each plan: the distance from the expected sample R2 to the limit,
    # from expected_R2() and ci_R2(), is no larger than the width at the
    # plan, at the 10 sample sizes after it, and at a spread of larger ones,
    # and is larger than the width at plan - 1 unless the plan is 2p + 3,
    # where the search begins.
    conditions <- expand.grid(
      side = c("Lower", "Upper"), random = c(TRUE, FALSE),
      true_R2 = c(0.10, 0.50, 0.80), p = c(2, 6, 12), stringsAsFactors = FALSE
    )
    conditions$width <- rep_len(c(0.04, 0.08, 0.12, 0.20), nrow(conditions))
    conditions$conf_level <- rep_len(c(0.95, 0.90, 0.99), nrow(conditions))
    at_floor <- 0
    for (i in seq_len(nrow(conditions))) {
      g <- conditions[i, ]
      info <- paste(unlist(g), collapse = " ")
      distance <- function(N) {
        e <- expected_R2(true_R2 = g[["true_R2"]], N = N, p = g[["p"]])[[
          "value"
        ]][1]
        ci <- suppressWarnings(ci_R2(
          R2 = e, N = N, p = g[["p"]],
          conf_level = g[["conf_level"]],
          random_predictors = g[["random"]]
        ))
        if (g[["side"]] == "Lower") {
          e - ci[["value"]][ci[["term"]] == "ci_lower"]
        } else {
          ci[["value"]][ci[["term"]] == "ci_upper"] - e
        }
      }
      plan <- suppressWarnings(ss_aipe_R2(
        true_R2 = g$true_R2, width = g$width, p = g$p, which_width = g$side,
        conf_level = g$conf_level, random_predictors = g$random,
        method = "analytic"
      ))$value
      expect_gte(plan, 2*g$p + 3)
      later <- unique(c(plan + 0:10, round(plan*c(1.2, 1.5, 2, 3, 5, 10, 30))))
      expect_true(all(vapply(later, distance, numeric(1)) <= g$width + 1e-9),
        info = info
      )
      if (plan > 2*g$p + 3) {
        expect_gt(distance(plan - 1), g$width)
      } else {
        at_floor <- at_floor + 1
      }
    }
    # Both kinds of plan are among the 36: at 2p + 3 and above it.
    expect_gt(at_floor, 0)
    expect_lt(at_floor, nrow(conditions))
  }
)

test_that(
  "the half-width search returns one more than the largest N that misses",
  {
    skip_on_cran()
    # .R2_half_width_search_N() on profiles whose answer is known by
    # evaluating every N: a distance A / sqrt(N) - B / N, which rises to one
    # maximum (of height h at N = N_peak) and then falls, beside a covering
    # width that falls, with and without a rounding term of the size the
    # limits carry.
    profile <- function(h, N_peak, rounding) {
      A <- 2*h*sqrt(N_peak)
      B <- h*N_peak
      upper <- function(N) A/sqrt(N) - B/N + rounding*sin(12.9898*N)
      list(upper = upper, distances = function(N) {
        up <- upper(N)
        low <- A/sqrt(N) + B/N
        c(up, max(up, low, up + low))
      })
    }
    brute <- function(upper, N_min, width, N_top) {
      Ns <- N_min:N_top
      miss <- upper(Ns) - width > 1e-9
      if (any(miss)) max(Ns[miss]) + 1 else N_min
    }
    withr::local_seed(20261114)
    kinds <- c(first = 0, later = 0, above_first = 0)
    for (i in 1:200) {
      h <- runif(1, 0.03, 0.3)
      N_peak <- exp(runif(1, log(2), log(400)))
      N_min <- sample(5:40, 1)
      width <- h*runif(1, 0.5, 1.5)
      pr <- profile(h, N_peak, rounding = sample(c(0, 1e-6, 1e-5), 1))
      got <- .R2_half_width_search_N(pr$distances, N_min, width, tol = 1e-9)
      expect_identical(got, brute(pr$upper, N_min, width, N_top = 20000),
        info = paste(h, N_peak, N_min, width)
      )
      # The plan is the first sample size; or the first sample size misses
      # and the plan is later; or the first sample size meets the target and
      # larger ones miss it.
      kind <- if (got == N_min) {
        "first"
      } else if (pr$upper(N_min) - width > 1e-9) {
        "later"
      } else {
        "above_first"
      }
      kinds[kind] <- kinds[kind] + 1
    }
    expect_true(all(kinds >= 20))
    # One of the third kind: the distance is within .05 at N = 10 and to
    # N = 30, larger from 31 to 209, and within it from 210 on.
    pr <- profile(h = 0.0625, N_peak = 64, rounding = 0)
    expect_lte(pr$upper(10), 0.05)
    expect_lte(pr$upper(30), 0.05)
    expect_gt(pr$upper(31), 0.05)
    expect_gt(pr$upper(209), 0.05)
    expect_identical(
      .R2_half_width_search_N(pr$distances, 10, 0.05, tol = 1e-9),
      210
    )
    # A sample size at which the distance cannot be computed misses.
    d <- function(N) {
      x <- if (N < 40) NA_real_ else 3/sqrt(N)
      c(x, 2*x)
    }
    expect_identical(.R2_half_width_search_N(d, 10, 1, tol = 1e-9), 40)
    expect_identical(.R2_half_width_search_N(d, 10, 0.1, tol = 1e-9), 900)
    # Within the width from the first sample size on: that size is the plan.
    expect_identical(
      .R2_half_width_search_N(function(N) c(0.01, 0.02), 7, 0.1, tol = 1e-9), 7
    )
    # A maximum one sample size wide. With the width 2e-6 below the height of
    # the maximum only N_peak misses, the first sample size meets the width,
    # and the search has to close on the maximum to find the miss.
    peaks <- expand.grid(N_peak = 20:80, N_min = c(7, 10, 13, 19))
    peaks$misses <- peaks$plan <- NA_real_
    for (i in seq_len(nrow(peaks))) {
      pr <- profile(h = 0.0625, N_peak = peaks$N_peak[i], rounding = 0)
      Ns <- peaks$N_min[i]:5000
      miss <- Ns[pr$upper(Ns) - (0.0625 - 2e-6) > 1e-9]
      peaks$misses[i] <- if (length(miss) == 1L) miss else NA_real_
      peaks$plan[i] <- .R2_half_width_search_N(pr$distances, peaks$N_min[i],
        0.0625 - 2e-6,
        tol = 1e-9
      )
    }
    expect_identical(peaks$misses, as.numeric(peaks$N_peak))
    expect_identical(peaks$plan, peaks$N_peak + 1)
    # Sample sizes that miss beyond the one the bisection ends on, as the
    # rounding of the limits produces. The distance is scale / N, within .01
    # from N = 100 * scale, and is raised above .01 at the sizes in `at`.
    # With misses at 102, 108, and 112 the bisection ends at 103 and the plan
    # is 113: not 103 (no step past the end of the bisection), 109 (the
    # search ended at the first sizes within the width after a miss), or 112
    # (a size that misses).
    bumps <- function(at, scale = 1) {
      function(N) c(scale/N + 0.002*(N %in% at), 4*scale/N + 0.002)
    }
    search_bumps <- function(at, scale = 1) {
      .R2_half_width_search_N(bumps(at, scale), 10, 0.01, tol = 1e-9)
    }
    expect_identical(search_bumps(c(102, 108, 112)), 113)
    # The search ends only after max(10, N / 50) consecutive sizes within the
    # width. Nine of them, 103 to 111 and 113 to 121, are not enough at
    # N = 103; nor are nineteen, 1000 to 1018, at N = 1000.
    expect_identical(search_bumps(c(102, 112, 122)), 123)
    expect_identical(search_bumps(1019, scale = 10), 1020)
    # A sample size the search cannot bound by N_max is refused, and the
    # message says what the search did not find.
    e <- tryCatch(
      .R2_half_width_search_N(function(N) c(1, 1), 7, 0.1,
        tol = 1e-9, N_max = 1e4
      ),
      error = function(e) e
    )
    expect_s3_class(e, "dmar_argument_invalid")
    expect_identical(e$arg, "width")
    expect_match(conditionMessage(e), "narrower than can be planned")
    expect_match(conditionMessage(e), "above 10,000, the largest sample size")
    # So is a search that has its bound and reaches N_max while it steps
    # through the sample sizes after the plan: with the distance 10 / N the
    # plan for .01 is 1000, and 20 sizes within the width are needed.
    ten_over_N <- function(N) c(10/N, 10/N)
    e <- tryCatch(
      .R2_half_width_search_N(ten_over_N, 10, 0.01,
        tol = 1e-9,
        N_max = 1005
      ),
      error = function(e) e
    )
    expect_s3_class(e, "dmar_argument_invalid")
    expect_identical(e$arg, "width")
    expect_match(
      conditionMessage(e),
      "reached 1,005, the largest sample size it tries"
    )
    expect_identical(
      .R2_half_width_search_N(ten_over_N, 10, 0.01, tol = 1e-9, N_max = 1100),
      1000
    )
    # Through ss_aipe_R2(), where the search stops at 10,000,000.
    e <- tryCatch(
      suppressWarnings(ss_aipe_R2(
        true_R2 = 0.30, width = 0.0001, p = 5,
        which_width = "Upper", method = "analytic"
      )),
      error = function(e) e
    )
    expect_s3_class(e, "dmar_argument_invalid")
    expect_identical(e$arg, "width")
    expect_match(conditionMessage(e), "narrower than can be planned")
    expect_match(conditionMessage(e), "10,000,000")
    # The fixed-predictor interval uses the same hypergeometric planning
    # value as the random-predictor interval. Independently evaluating that
    # value (mpmath) and the conditional noncentral F quantiles (Boost)
    # gives upper distances .000500010139573126 and .000499988987299194
    # at N=11350 and 11351, respectively.
    distances <- function(N) {
      e <- expected_R2(true_R2 = 0.98, N = N, p = 5)[["value"]][1]
      ci <- ci_R2(R2 = e, N = N, p = 5, random_predictors = FALSE)
      c(
        lower = e - ci[["value"]][ci[["term"]] == "ci_lower"],
        upper = ci[["value"]][ci[["term"]] == "ci_upper"] - e
      )
    }
    expect_equal(expected_R2(0.98, 11350, 5)[["value"]], 0.9800053582377583,
      tolerance = 1e-14
    )
    expect_gt(distances(11350)[["upper"]], 0.0005)
    for (N in c(11351, 11400, 13312, 26624)) {
      expect_lte(distances(N)[["upper"]], 0.0005)
    }
    expect_gt(sum(distances(26624)), 0.0005)
    expect_equal(unname(distances(53248)), c(
      0.000244637345140686,
      0.000235828462676113
    ),
    tolerance = 1e-9
    )
    plan <- ss_aipe_R2(
      true_R2 = 0.98, width = 0.0005, p = 5,
      which_width = "Upper", random_predictors = FALSE, method = "analytic"
    )
    expect_equal(plan[["value"]][plan[["term"]] == "necessary_N"], 11351)
  }
)

test_that(
  base::paste0(
    "a half-width plan with random predictors is the sample size at which ",
    "the distance passes the width"
  ),
  {
    skip_on_cran()
    # With true_R2 = .30, p = 15, and a 99 percent interval the distance to
    # the upper limit falls through .03 between N = 3688, where it is above
    # .03 by 3.0e-6, and N = 3689, where it is within it by 7.4e-7, and it
    # stays within .03 from there on. The limits are computed to about 12
    # significant digits, so the distance passes the width once.
    distance <- function(N) {
      e <- expected_R2(true_R2 = 0.30, N = N, p = 15)[["value"]][1]
      ci <- suppressWarnings(ci_R2(R2 = e, N = N, p = 15, conf_level = 0.99))
      ci[["value"]][ci[["term"]] == "ci_upper"] - e
    }
    for (N in 3680:3688) expect_gt(distance(N), 0.03)
    for (N in c(3689:3770, 4000, 6000, 20000)) expect_lte(distance(N), 0.03)
    expect_identical(suppressWarnings(ss_aipe_R2(
      true_R2 = 0.30, width = 0.03, p = 15, conf_level = 0.99,
      which_width = "Upper", method = "analytic"
    ))$value, 3689)
  }
)

test_that("a lower limit between 0 and 1e-6 is found in a half-width search", {
  skip_on_cran()
  # With true_R2 = .10, p = 3, and a 99 percent interval the lower limit at
  # the expected sample R2 is 0 up to N = 98 and .0003 at N = 100. At
  # N = 99 it lies between 0 and 1e-6: the distribution function of the
  # sample R2 at the expected value is above .995 for a population value of
  # 0 and below .995 for one of 1e-6, and ci_R2() returns the two limits in
  # order without a warning.
  expected <- function(N) {
    expected_R2(true_R2 = 0.10, N = N, p = 3)[["value"]][
      1
    ]
  }
  limits <- function(N) {
    ci <- ci_R2(R2 = expected(N), N = N, p = 3, conf_level = 0.99)
    c(
      lower = ci[["value"]][ci[["term"]] == "ci_lower"],
      upper = ci[["value"]][ci[["term"]] == "ci_upper"]
    )
  }
  expect_gt(.random_R2_cdf(expected(99), 0, 99, 3), 0.995)
  expect_lt(.random_R2_cdf(expected(99), 1e-6, 99, 3), 0.995)
  expect_no_warning(at_99 <- limits(99))
  expect_gt(at_99[["lower"]], 0)
  expect_lte(at_99[["lower"]], 1e-6)
  expect_identical(limits(98)[["lower"]], 0)
  expect_identical(round(limits(100)[["lower"]], 4), 0.0003)
  plan <- function(which_width, width) {
    seen <- new.env()
    seen$classes <- character()
    value <- withCallingHandlers(
      ss_aipe_R2(
        true_R2 = 0.10, width = width, p = 3, conf_level = 0.99,
        which_width = which_width, method = "analytic"
      )[["value"]],
      warning = function(w) {
        seen$classes <- c(seen$classes, class(w)[1L])
        invokeRestart("muffleWarning")
      }
    )
    list(value = value, classes = seen$classes)
  }
  # "Upper", width .175: the plan is 94, and the search evaluates the ten
  # sample sizes after it.
  expect_gt(limits(93)[["upper"]] - expected(93), 0.175)
  expect_lte(limits(94)[["upper"]] - expected(94), 0.175)
  upper <- plan("Upper", 0.175)
  expect_identical(upper$value, 94)
  expect_false("dmar_result_qualified" %in% upper$classes)
  # "Lower", width .1255: the distance at N = 99 is the expected sample R2
  # less a limit below 1e-6, which is larger than the width, and the
  # distance at N = 100 is within it, so the plan is 100.
  expect_gt(expected(99) - at_99[["lower"]], 0.1255)
  expect_lte(expected(100) - limits(100)[["lower"]], 0.1255)
  lower <- plan("Lower", 0.1255)
  expect_identical(lower$value, 100)
  expect_false("dmar_result_qualified" %in% lower$classes)
  # "Lower", width .127: the plan, 95, is below N = 99, where the distance
  # is within the width as well.
  expect_gt(expected(94) - limits(94)[["lower"]], 0.127)
  expect_lte(expected(95), 0.127)
  lower <- plan("Lower", 0.127)
  expect_identical(lower$value, 95)
  expect_false("dmar_result_qualified" %in% lower$classes)
})

test_that("simulation is refused with a half-width", {
  skip_on_cran()
  for (w in c("Lower", "Upper")) {
    e <- tryCatch(
      suppressWarnings(ss_aipe_R2(
        true_R2 = 0.30, width = 0.10, p = 3,
        which_width = w, method = "simulation"
      )),
      error = function(e) e
    )
    expect_s3_class(e, "dmar_argument_invalid")
    expect_match(conditionMessage(e), "Simulation requires which_width")
  }
})

test_that("a width that is left out is refused by name", {
  skip_on_cran()
  # width has no default to plan with. Left out, or given as NULL, it is
  # refused in its own name before any search starts, for each which_width
  # and with assurance.
  for (w in c("Full", "Lower", "Upper")) {
    e <- tryCatch(ss_aipe_R2(true_R2 = 0.30, p = 3, which_width = w),
      error = function(e) e
    )
    expect_s3_class(e, "dmar_argument_invalid")
    expect_identical(e$arg, "width")
    expect_match(conditionMessage(e), "You need to specify 'width'",
      fixed = TRUE
    )
  }
  e <- tryCatch(
    ss_aipe_R2(
      true_R2 = 0.30, p = 3, width = NULL, assurance =
        0.80
    ),
    error = function(e) e
  )
  expect_s3_class(e, "dmar_argument_invalid")
  expect_identical(e$arg, "width")
})

test_that(
  base::paste0(
    "a full-width plan with random predictors is the first N whose ",
    "interval is within the width"
  ),
  {
    skip_on_cran()
    # With true_R2 = .10, p = 3, and a 99 percent interval the search for
    # random predictors starts from the fixed-predictor plans, 87 for a width
    # of .29 and 96 for .28, and passes through N = 99, where the lower limit
    # lies between 0 and 1e-6. The reference here sums the distribution
    # function in base R, as a negative binomial mixture of beta
    # distributions, inverts it with uniroot() over a bracket that includes
    # 0, and takes the first N whose width is within the target.
    p <- 3L
    expected <- function(N) {
      expected_R2(
        true_R2 = 0.10, N = N,
        p = p
      )[["value"]][
        1
      ]
    }
    reference_width <- function(N) {
      R2 <- expected(N)
      at <- function(rho2) {
        if (rho2 == 0) {
          return(pbeta(R2, p/2, (N - p - 1)/2))
        }
        size <- (N - 1)/2
        k <- 0:qnbinom(1e-17, size, 1 - rho2, lower.tail = FALSE)
        sum(dnbinom(k, size, 1 - rho2)*pbeta(R2, p/2 + k, (N - p - 1)/2))
      }
      invert <- function(target) {
        uniroot(function(r) at(r) - target, c(0, 0.999), tol = 1e-13)[["root"]]
      }
      lower <- if (at(0) <= 0.995) 0 else invert(0.995)
      upper <- if (at(0) <= 0.005) NA_real_ else invert(0.005)
      upper - lower
    }
    candidates <- 80:130
    widths <- vapply(candidates, reference_width, numeric(1))
    tol <- formals(ss_aipe_R2)$tol
    first_within <- function(w) candidates[which(widths <= w + tol)[1L]]
    expect_identical(first_within(0.29), 103L)
    expect_identical(first_within(0.28), 111L)
    plan <- function(width, random_predictors = TRUE) {
      suppressWarnings(ss_aipe_R2(
        true_R2 = 0.10, p = p, conf_level = 0.99,
        width = width,
        random_predictors = random_predictors, method = "analytic"
      )[["value"]])
    }
    expect_identical(plan(0.29), 103)
    expect_identical(plan(0.28), 111)
    # The widths on either side of each plan.
    expect_gt(widths[candidates == 102], 0.29)
    expect_gt(widths[candidates == 110], 0.28)
    # Fixed-predictor plans do not pass through the random-predictor limits.
    expect_identical(plan(0.29, FALSE), 87)
    expect_identical(plan(0.28, FALSE), 96)
  }
)

test_that(
  base::paste0(
    "ss_aipe_R2() warns about the clamp only when the planned interval is ",
    "clamped"
  ),
  {
    skip_on_cran()
    # The search passes through small sample sizes at which ci_nc_F() clamps
    # the lower limit; those do not bear on the plan and give no warning.
    # Here the interval at the plan of 502 is not clamped.
    expect_silent(ok <- ss_aipe_R2(
      true_R2 = 0.10, p = 2, width = 0.10, method = "analytic"
    ))
    expect_identical(ok$value, 502)
    # With fixed predictors and true_R2 = .05 the interval at the plan of 81
    # has a lower limit of 0, and the warning says so.
    w <- tryCatch(
      ss_aipe_R2(
        true_R2 = 0.05, p = 5, width = 0.2,
        random_predictors = FALSE, method = "analytic"
      ),
      warning = function(w) w
    )
    expect_s3_class(w, "dmar_nc_F_clamp")
    expect_identical(w$N, 81)
    ci <- suppressWarnings(ci_R2(
      R2 = expected_R2(0.05, 81, 5)$value, N = 81,
      p = 5, random_predictors = FALSE
    ))
    expect_identical(ci$value[ci$term == "ci_lower"], 0)
    # Random-predictor limits do not use ci_nc_F().
    expect_no_warning(ss_aipe_R2(
      true_R2 = 0.05, p = 5, width = 0.2, method = "analytic"
    ))
  }
)

test_that(
  base::paste0(
    "ss_aipe_R2() refuses a number of predictors that is not a whole ",
    "number of at least 1"
  ),
  {
    expect_error(ss_aipe_R2(true_R2 = 0.5, width = 0.2, p = 2.5),
      class = "dmar_argument_invalid"
    )
    expect_error(ss_aipe_R2(true_R2 = 0.5, width = 0.2, p = 0),
      class = "dmar_argument_invalid"
    )
    expect_error(
      ss_aipe_R2_sensitivity(
        true_R2 = 0.5, supposed_R2 = 0.5,
        width = 0.2, p = 2.5, G = 10
      ),
      class = "dmar_argument_invalid"
    )
  }
)

test_that("random-predictor assurance checks the upper planning point", {
  # At the initial N of 22, the optimized candidate's upper planning
  # point is R2 = .35656. Check every integer up to the first width
  # within .50 there. This is a check of the planning criterion.
  # Under joint normality, mixing the conditional noncentral beta over
  # the random predictors gives negative-binomial weights on beta CDFs,
  # the distribution the planner's limits come from.
  upper_point <- 0.35656
  exact_width <- function(N) {
    probability <- function(rho_squared) {
      if (rho_squared == 0) {
        return(pbeta(upper_point, 1.5, (N - 4)/2))
      }
      size <- (N - 1)/2
      prob <- 1 - rho_squared
      j <- seq.int(0, qnbinom(1 - 1e-12, size, prob))
      sum(dnbinom(j, size, prob)*pbeta(upper_point, 1.5 + j, (N - 4)/2))
    }
    limit <- function(target) {
      if (probability(0) <= target) {
        return(0)
      }
      uniroot(function(r) probability(r) - target, c(0, 0.8))[["root"]]
    }
    limit(0.025) - limit(0.975)
  }
  candidates <- 22:37
  widths <- vapply(candidates, exact_width, numeric(1))
  expect_true(all(widths[candidates < 37] > 0.5))
  expect_lt(widths[candidates == 37], 0.5)
  plan <- ss_aipe_R2(
    true_R2 = 0.12, p = 3, width = 0.5, assurance = 0.8, method = "analytic"
  )
  expect_equal(plan[["value"]], candidates[which(widths <= 0.5)[1]])
})

test_that("the interior width can determine the assurance plan", {
  # The upper planning points in these two cases accept 43 and 42.
  # The interval at each interior planning point still exceeds .50 at 44.
  for (population in c(0.46, 0.55)) {
    interior <- if (population == 0.46) 0.4395391 else 0.4544098
    width_at <- function(N) {
      fit <- ci_R2(R2 = interior, p = 8, N = N)
      diff(fit[["value"]][c(1, 3)])
    }
    expect_gt(width_at(44), 0.5)
    expect_lt(width_at(45), 0.5)
    plan <- ss_aipe_R2(
      true_R2 = population, p = 8, width = 0.5, assurance = 0.95,
      method = "analytic"
    )
    expect_equal(plan[["value"]], 45)
  }
})

test_that("a simulated search returns the passing member of an adjacent pair", {
  trace <- new.env(parent = emptyenv())
  testthat::local_mocked_bindings(
    ss_aipe_R2_sensitivity = function(specified_N, G, ...) {
      trace[["sizes"]] <- c(trace[["sizes"]], specified_N)
      trace[["counts"]] <- c(trace[["counts"]], G)
      width_N <- if (G == 10L) 23L else 19L
      assurance_N <- if (G == 10L) 28L else 37L
      out <- data.frame(
        term = c("mean_ci_width", "pct_ci_less_width"),
        value = c(
          0.5 - sign(specified_N - width_N)/10,
          0.8 + sign(specified_N - assurance_N)/10
        )
      )
      attr(out, "simulation") <- list(attempted = G, returned = G/2)
      out
    },
    .package = "DMAR"
  )
  for (assurance in list(NULL, 0.8)) {
    trace[["sizes"]] <- numeric()
    trace[["counts"]] <- integer()
    plan <- ss_aipe_R2(
      true_R2 = 0.12, p = 3L, width = 0.5, assurance = assurance,
      method = "simulation", G_initial = 10L, G = 100L
    )
    expected_N <- if (is.null(assurance)) 19L else 37L
    fine <- trace[["sizes"]][trace[["counts"]] == 100L]
    # The target is met exactly at the boundary. The adjacent smaller N fails.
    expect_equal(plan[["value"]], expected_N)
    expect_true(all(c(expected_N - 1L, expected_N) %in% fine))
    expect_identical(anyDuplicated(fine), 0L)
    expect_identical(rle(trace[["counts"]])[["values"]], c(10L, 100L))
  }
})

test_that("a simulated search respects its floor and bounds its expansion", {
  search <- DMAR:::.R2_simulated_width_search
  trace <- new.env(parent = emptyenv())
  record <- function(N, G) {
    trace[["sizes"]] <- c(trace[["sizes"]], N)
    trace[["passes"]]
  }
  trace[["passes"]] <- TRUE
  expect_equal(search(22L, 5L, 5L, record), 5L)
  expect_equal(min(trace[["sizes"]]), 5L)
  trace[["sizes"]] <- numeric()
  expect_equal(search(5L, 5L, 5L, record), 5L)
  expect_length(trace[["sizes"]], 1L)

  trace[["passes"]] <- FALSE
  trace[["sizes"]] <- numeric()
  err <- tryCatch(search(5L, 5L, 5L, record), error = identity)
  expect_s3_class(err, "dmar_computation_failed")
  expect_identical(err[["reason"]], "search_limit")
  expect_equal(err[["last_N"]], max(trace[["sizes"]]))
  expect_true(all(diff(trace[["sizes"]]) > 0))
  expect_lte(length(trace[["sizes"]]), 11L)
})

test_that("a simulated planner reports an undefined conditional criterion", {
  testthat::local_mocked_bindings(
    ss_aipe_R2_sensitivity = function(...) {
      data.frame(
        term = c("mean_ci_width", "pct_ci_less_width"),
        value = c(NA_real_, NA_real_)
      )
    },
    .package = "DMAR"
  )
  for (assurance in list(NULL, 0.8)) {
    err <- tryCatch(ss_aipe_R2(
      true_R2 = 0.12, p = 3L, width = 0.5, assurance = assurance,
      method = "simulation", G_initial = 10L, G = 100L
    ), error = identity)
    expect_s3_class(err, "dmar_computation_failed")
    expect_identical(err[["reason"]], "no_finite_intervals")
    expect_equal(err[["G"]], 10L)
    expect_gte(err[["N"]], 5L)
  }
})

test_that("the analytical start for simulation respects its numerical bound", {
  start <- DMAR:::.R2_simulation_width_start
  expect_equal(start(5L, function(N) N >= 37L, maximum = 40L), 37L)
  expect_equal(start(5L, function(N) TRUE, maximum = 40L), 5L)
  err <- tryCatch(
    start(5L, function(N) N >= 41L, maximum = 40L),
    error = identity
  )
  expect_s3_class(err, "dmar_computation_failed")
  expect_identical(err[["reason"]], "starting_width_limit")
  expect_equal(err[["max_N"]], 40L)
})

test_that("both predictor models can select the smallest feasible design", {
  withr::local_seed(113L)
  for (random in c(TRUE, FALSE)) {
    for (p in c(1L, 3L)) {
      set.seed(113L)
      plan <- ss_aipe_R2(
        true_R2 = 0.12, p = p, width = 0.99, random_predictors = random,
        method = "simulation", G_initial = 6L, G = 10L
      )
      expect_equal(plan[["value"]], p + 2L)
    }
  }
})
