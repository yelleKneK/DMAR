test_that("equivalence_r() returns documented rows", {
  res <- equivalence_r(r = 0.05, N = 200, cor_upper = 0.10)
  expect_setequal(
    res$term,
    c(
      "r", "z_lower_test", "z_upper_test",
      "p_lower", "p_upper", "p_tost",
      "ci_lower", "ci_upper",
      "cor_lower", "cor_upper",
      "equivalent", "N"
    )
  )
  expect_identical(res$value[res$term == "N"], 200)
})

test_that("equivalence_r() declares equivalence for r near 0 with large n", {
  res <- equivalence_r(r = 0.01, N = 1000, cor_upper = 0.10)
  expect_equal(res$value[res$term == "equivalent"], 1)
})

test_that("equivalence_r() does not declare equivalence for r near the bound", {
  res <- equivalence_r(r = 0.18, N = 100, cor_upper = 0.20)
  expect_equal(res$value[res$term == "equivalent"], 0)
})

test_that("equivalence_r() raw-data interface matches summary interface", {
  withr::local_seed(113)
  x <- rnorm(150)
  y <- 0.04*x + rnorm(150)
  r_obs <- cor(x, y)
  r1 <- equivalence_r(x = x, y = y, cor_upper = 0.15)
  r2 <- equivalence_r(r = r_obs, N = 150, cor_upper = 0.15)
  expect_equal(r1$value[r1$term == "p_tost"],
    r2$value[r2$term == "p_tost"],
    tolerance = 1e-10
  )
})

test_that(
  "results_sentence() reports the TOST p-value, on the table and on its tidy()",
  {
    # The TOST p-value here is .187. Reporting only p_lower would label the
    # comparison as p < .0001 despite the lack of equivalence.
    e <- equivalence_r(r = 0.15, N = 300, cor_lower = 0.2, cor_upper = 0.2)
    p <- setNames(e$value, e$term)
    expect_lt(p[["p_lower"]], 1e-4)
    expect_identical(p[["equivalent"]], 0)
    want <- paste0(
      "r = 0.15, 90% CI [0.06, 0.24], TOST p = ",
      format_p(p[["p_tost"]])
    )
    expect_identical(want, "r = 0.15, 90% CI [0.06, 0.24], TOST p = 0.1870")
    expect_identical(results_sentence(e), want)
    expect_identical(results_sentence(generics::tidy(e)), want)
    expect_identical(attr(e, "p_sentence"), "p_tost")
  }
)
