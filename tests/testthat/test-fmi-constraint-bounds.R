test_that("active, inactive and fixed derived quantities are distinguished", {
  set.seed(931)
  n <- 150
  x <- rnorm(n)
  z <- rnorm(n)
  d <- data.frame(x = x, z = z, y = 0.6*x + 0.3*z + rnorm(n))
  d$y[seq(3, n, 5)] <- NA
  make <- function(constraint) {
    suppressWarnings(lavaan::sem(
      paste(
        "y ~ a*x+b*z", constraint, "held := a+b", "free := a-b",
        sep = "\n"
      ),
      data = d, missing = "ml", fixed.x = FALSE
    ))
  }
  expect_error(fraction_missing_information(make("a < .1")),
    class = "dmar_fmi_active_bound"
  )
  inactive <- fraction_missing_information(make("a < 2"))
  expect_true(all(is.finite(inactive$fmi)))
  fit <- make("a+b == .6")
  es <- fraction_missing_information(fit)
  expect_identical(attr(es, "fixed_by_constraint"), "held")
  expect_true(is.na(es$fmi[es$term == "held"]))
  expect_equal(es$se_observed[es$term == "held"], 0)
  expect_equal(es$fmi[es$term == "free"], es$fmi[es$term == "y ~ x"],
    tolerance = 1e-7
  )
})

test_that(
  "literal constants and a varying absolute-value definition remain distinct",
  {
    set.seed(8004)
    d <- data.frame(x = rnorm(150))
    d$y <- 0.7*d$x + rnorm(150)
    d$y[seq(2, 150, 5)] <- NA
    fit <- lavaan::sem("y ~ a*x\nconstant := 2\nmagnitude := abs(a)",
      data = d, missing = "ml", fixed.x = FALSE
    )
    es <- fraction_missing_information(fit)
    expect_true(is.na(es$fmi[es$term == "constant"]))
    expect_equal(es$se_observed[es$term == "constant"], 0)
    expect_equal(attr(es, "fixed_by_constraint"), "constant")
    expect_true(is.finite(es$fmi[es$term == "magnitude"]))
  }
)
