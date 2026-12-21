test_that("ss_aipe_cliff_delta() returns documented rows and width <= target", {
  res <- ss_aipe_cliff_delta(true_delta = 0.30, width = 0.20)
  expect_setequal(
    res$term,
    c(
      "n_1", "n_2", "necessary_N", "expected_width",
      "true_delta", "ratio", "width", "conf_level"
    )
  )
  expect_lte(res$value[res$term == "expected_width"], 0.20 + 1e-6)
})

test_that("ss_aipe_cliff_delta() unbalanced allocation needs larger total N", {
  bal <- ss_aipe_cliff_delta(0.30, 0.20, ratio = 1)
  unbal <- ss_aipe_cliff_delta(0.30, 0.20, ratio = 3)
  expect_gt(
    unbal$value[unbal$term == "necessary_N"],
    bal$value[bal$term == "necessary_N"]
  )
})

test_that(
  "Cliff assurance selects an explicit event and reports both denominators",
  {
    expect_error(
      ss_aipe_cliff_delta(0.3, 0.8, assurance = 0.8), "assurance_event"
    )
    for (event in c("conditional", "joint")) {
      fit <- ss_aipe_cliff_delta(0.8, 1.4,
        assurance = 0.6, assurance_event = event,
        candidate_sizes = c(2, 4, 8, 16, 32), G = 80, seed = 91
      )
      x <- attr(fit, "evaluation")
      expect_equal(x$attempted, x$usable + x$failed)
      expect_equal(x$events$denominator[1:2], c(x$usable, x$attempted))
      expect_equal(x$events$numerator[1], x$events$numerator[2])
      expect_identical(attr(fit, "assurance_event"), event)
      expect_true(tail(attr(fit, "search")[[event]], 1) >= 0.6)
    }
  }
)

test_that("ss_aipe_cliff_delta() rejects bad inputs", {
  expect_error(ss_aipe_cliff_delta(1.2, 0.2), "in \\(-1, 1\\)")
  expect_error(ss_aipe_cliff_delta(0.3, 0), "positive")
})

test_that(
  base::paste0(
    "ss_aipe_cliff_delta() gives each group at least the two observations ",
    "cliff_delta() needs"
  ),
  {
    # The variance bound asks for one observation per group here, which
    # cliff_delta() and ss_aipe_cliff_delta_sensitivity() refuse, so the plan
    # gives each group two.
    plan <- ss_aipe_cliff_delta(true_delta = 0.99, width = 0.60)
    n <- setNames(plan$value, plan$term)
    expect_identical(unname(n[c("n_1", "n_2", "necessary_N")]), c(2, 2, 4))
    # The plan can be analyzed: cliff_delta() accepts groups of that size.
    expect_s3_class(cliff_delta(c(1, 2), c(1.5, 3)), "data.frame")
    # Unequal ratios keep whole-number allocations above the minimum.
    for (r in c(0.4, 2.5)) {
      p_r <- ss_aipe_cliff_delta(true_delta = 0.95, width = 0.9, ratio = r)
      v <- setNames(p_r$value, p_r$term)
      expect_true(all(v[c("n_1", "n_2")] >= 2))
      expect_true(all(v[c("n_1", "n_2")] == round(v[c("n_1", "n_2")])))
    }
    # Plans above the minimum are unchanged.
    expect_identical(
      ss_aipe_cliff_delta(0.30, width = 0.20)$value[1:3],
      c(350, 350, 700)
    )
  }
)
