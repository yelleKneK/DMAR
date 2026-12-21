test_that("mauchly_test() returns 1 with k = 2 (sphericity is trivial)", {
  withr::local_seed(113)
  Y <- matrix(rnorm(40), nrow = 20, ncol = 2)
  res <- mauchly_test(Y)
  expect_equal(res$W, 1)
  expect_equal(res$p_value, 1)
})

test_that(
  "mauchly_test() chi square approximation is non-negative and df is correct",
  {
    withr::local_seed(113)
    Y <- matrix(rnorm(30*5), nrow = 30)
    res <- mauchly_test(Y)
    expect_gte(res$statistic, 0)
    expect_equal(res$df, 5*4/2 - 1) # = 9
    expect_true(res$W > 0 && res$W <= 1)
  }
)
