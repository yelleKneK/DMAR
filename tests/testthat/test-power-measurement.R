test_that(
  "ICC, alpha and CV power agree with their sampling laws and crossing",
  {
    value <- function(x, row) x$value[match(row, x$term)]
    for (f in list(
      function(n) ss_power_icc(0.6, 0.4, 3, specified_N = n),
      function(n) ss_power_alpha(0.85, 0.75, 5, specified_N = n),
      function(n) ss_power_cv(0.5, 0.3, specified_N = n)
    )) {
      plan <- f(NULL)
      n <- value(plan, "necessary_N")
      expect_gte(value(f(n), "actual_power"), 0.85)
      expect_lt(value(f(n - 1), "actual_power"), 0.85)
    }
    for (alternative in c("less", "greater", "two.sided")) {
      expect_equal(value(ss_power_icc(0.5, 0.5, 3,
                           specified_N = 40,
                           alternative = alternative
                         ), "actual_power"), 0.05)
      expect_equal(value(ss_power_alpha(0.5, 0.5, 3,
                           specified_N = 40,
                           alternative = alternative
                         ), "actual_power"), 0.05)
      expect_equal(value(ss_power_cv(0.4, 0.4,
                           specified_N = 40,
                           alternative = alternative
                         ), "actual_power"), 0.05, tolerance = 1e-7)
    }
    expect_equal(
      value(ss_power_omega_squared(0.12, 3, specified_N = 60), "actual_power"),
      pf(qf(0.95, 2, 57), 2, 57, ncp = 60*0.12/0.88, lower.tail = FALSE)
    )
    n <- 17
    m <- 23
    comp <- ss_power_cliff_delta(0.35, specified_N = c(n, m), G = 60, seed = 71)
    set.seed(71)
    ref <- replicate(60, wilcox.test(rnorm(n, sqrt(2)*qnorm(0.675)), rnorm(m),
                       exact = FALSE, correct = FALSE
                     )$p.value <= 0.05)
    expect_equal(value(comp, "rejected"), sum(ref))
  }
)
