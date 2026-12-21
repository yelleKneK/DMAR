test_that(
  "normal-approximation planners attain the target at the first integer",
  {
    for (p in list(c(0.15, 0.4), c(0.45, 0.3))) {
      for (sided in c("two_sided", "one_sided")) for (strict in c(
        FALSE,
        TRUE
      )) {
        fit <- ss_power_prop(p[1], p[2], alternative = sided, strict = strict)
        n <- fit$value[1]
        alt <- sub("_", ".", sided, fixed = TRUE)
        ref <- stats::power.prop.test(
          p1 = p[1], p2 = p[2], power = 0.80,
          alternative = alt, strict = strict
        )$n
        expect_equal(n, ceiling(ref))
        expect_equal(generics::tidy(fit)$estimate, n)
        expect_gte(generics::tidy(fit)$power, 0.8)
      }
    }
    v <- ss_power_cramers_V(0.2, n_rows = 3, n_columns = 4)
    n <- v$value[1]
    critical <- stats::qchisq(0.95, 6)
    power <- function(N) {
      stats::pchisq(critical, 6,
        ncp = N*2*0.2^2,
        lower.tail = FALSE
      )
    }
    expect_gte(power(n), 0.8)
    expect_lt(power(n - 1), 0.8)
    expect_equal(generics::tidy(v)$power, power(n))
    expect_error(ss_power_prop(0.2, 0.2), class = "dmar_argument_invalid")
  }
)

test_that("width, assurance and power enumerate all attainable count pairs", {
  oracle <- function(n, p1, p2, level, width, margin) {
    # Obtain Wilson limits by inversion in base R, independently of DMAR.
    ci <- vapply(0:n, function(x) {
      suppressWarnings(stats::prop.test(x, n,
                         correct = FALSE,
                         conf.level = level
                       )$conf.int)
    }, c(0, 0))
    a <- (0:n)/n
    p <- outer(stats::dbinom(0:n, n, p1), stats::dbinom(0:n, n, p2))
    d <- outer(a, a, "-")
    lo <- d - sqrt(outer((a - ci[1, ])^2, (ci[2, ] - a)^2, "+"))
    hi <- d + sqrt(outer((ci[2, ] - a)^2, (a - ci[1, ])^2, "+"))
    c(
      width = sum(p*(hi - lo)), assurance = sum(p*(hi - lo <= width)),
      equivalence = sum(p*(lo > -margin & hi < margin)),
      noninferiority = sum(p*(lo > -margin)),
      nonsuperiority = sum(p*(hi < margin))
    )
  }
  for (p in list(c(0.2, 0.4), c(0, 1), c(0.02, 0.08))) {
    for (a in list(NULL, 0.6)) {
      fit <- ss_aipe_prop_diff(p[1], p[2], 0.8, assurance = a)
      n <- fit$value[1]
      ref <- vapply(seq_len(n), function(i) {
        oracle(i, p[1], p[2], 0.95, 0.8, 0.5)
      }, numeric(5))
      if (is.null(a)) {
        expect_equal(n, min(which(ref["width", ] <= 0.8)))
        expect_equal(fit$value[fit$term == "expected_width"], ref["width", n],
          ignore_attr = TRUE
        )
      } else {
        expect_equal(n, min(which(ref["assurance", ] >= a)))
        expect_equal(fit$value[fit$term == "assurance_attained"],
          ref["assurance", n],
          ignore_attr = TRUE
        )
      }
      expect_equal(generics::tidy(fit)$width, 0.8)
    }
  }
  for (h in c("equivalence", "noninferiority", "nonsuperiority")) {
    f <- ss_power_equivalence_prop(0.4, 0.3,
      prop_diff_lower = 0.5,
      prop_diff_upper = 0.5,
      desired_power = 0.6, hypothesis = h
    )
    n <- f$value[1]
    ref <- vapply(seq_len(n), function(i) {
      oracle(i, 0.4, 0.3, 0.9, 0.8, 0.5)[h]
    }, numeric(1))
    expect_equal(n, min(which(ref >= 0.6)))
    expect_equal(generics::tidy(f)$power, unname(ref[n]))
  }
  expect_error(ss_aipe_prop_diff(0.1, 0.2, 0.3, assurance = Inf),
    class = "dmar_assurance_invalid"
  )
  expect_error(ss_aipe_prop_diff(0.1, 0.2, 0.3, assurance = 0.5),
    class = "dmar_assurance_invalid"
  )
  expect_error(ss_aipe_prop_diff(0.5, 0.5, 0.01, max_n_per_group = 3),
    class = "dmar_planning_target_unattained"
  )
})
