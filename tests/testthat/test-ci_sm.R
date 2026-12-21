test_that("ci_sm() returns the expected 3-row tidy data frame", {
  result <- ci_sm(sm = 0.5, N = 50, conf_level = 0.95)
  expect_s3_class(result, "data.frame")
  expect_named(result, c("term", "value", "conf_level", "result_id"))
  expect_equal(result$term, c("ci_lower", "std_mean", "ci_upper"))
})

test_that("ci_sm() ci_lower < std_mean < ci_upper", {
  result <- ci_sm(sm = 0.5, N = 50, conf_level = 0.95)
  ll <- result$value[result$term == "ci_lower"]
  est <- result$value[result$term == "std_mean"]
  ul <- result$value[result$term == "ci_upper"]
  expect_lt(ll, est)
  expect_lt(est, ul)
})

test_that(
  "ci_sm() accepts (mean, sd) in place of sm and gives consistent results",
  {
    m <- 5
    s <- 2
    n <- 50
    r1 <- ci_sm(sm = m/s, N = n, conf_level = 0.95)
    r2 <- ci_sm(mean = m, sd = s, N = n, conf_level = 0.95)
    expect_equal(r1$value, r2$value, tolerance = 1e-8)
  }
)

test_that(
  base::paste0(
    "ci_sm() labels the confidence level correctly when alpha bounds are ",
    "supplied"
  ),
  {
    # Supplied tail areas define the interval level. A 90% interval formed this
    # way records 90% even when the default conf_level would be .95.
    a <- ci_sm(sm = 0.5, N = 50, alpha_lower = 0.05, alpha_upper = 0.05)
    expect_equal(attr(a, "conf_level"), 0.90, tolerance = 1e-12)
    expect_equal(a$value, ci_sm(sm = 0.5, N = 50, conf_level = 0.90)$value,
      tolerance = 1e-9
    )
    # The conf_level path still labels correctly.
    expect_equal(
      attr(ci_sm(sm = 0.5, N = 50, conf_level = 0.95), "conf_level"),
      0.95
    )
    # Mixing an explicit conf_level with alpha bounds is rejected.
    expect_error(
      ci_sm(
        sm = 0.5, N = 50, conf_level = 0.99, alpha_lower = 0.05,
        alpha_upper = 0.05
      ),
      "cannot mix"
    )
  }
)
