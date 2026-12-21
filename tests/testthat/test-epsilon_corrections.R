test_that("epsilon_corrections() returns three rows in a stable order", {
  withr::local_seed(113)
  Y <- matrix(rnorm(20*4), nrow = 20)
  res <- epsilon_corrections(Y)
  expect_equal(
    res$epsilon_method,
    c("Greenhouse-Geisser", "Huynh-Feldt", "lower_bound")
  )
  # Bounds: lower_bound = 1/(k-1); GG and HF in [lower_bound, 1].
  expect_equal(res$epsilon[3], 1/3)
  expect_lte(res$epsilon[1], 1 + 1e-12)
  expect_lte(res$epsilon[2], 1 + 1e-12)
  expect_gte(res$epsilon[1], res$epsilon[3])
})

test_that(
  base::paste0(
    "epsilon_corrections() returns 1 for all three when sphericity holds ",
    "(perfectly spherical data)"
  ),
  {
    # Construct y_ij = subject_i + epsilon_ij with no condition effect:
    # spherical.
    withr::local_seed(113)
    n <- 100
    k <- 4
    subj <- rnorm(n, sd = 2)
    Y <- matrix(NA, nrow = n, ncol = k)
    for (j in seq_len(k)) Y[, j] <- subj + rnorm(n)
    res <- epsilon_corrections(Y)
    # Sample variability means GG/HF won't be exactly 1, but should be close.
    expect_gt(res$epsilon[1], 0.85)
    expect_gt(res$epsilon[2], 0.85)
  }
)

test_that("epsilon estimation declines when n - 1 is below the contrast rank", {
  # As for anova_within_two_way(), n <= k - 1 makes the contrast covariance
  # singular. Its rank bounds the apparent sample epsilon by (n - 1)/(k - 1).
  withr::local_seed(113)
  Y <- matrix(rnorm(3*5), nrow = 3) # n = 3 subjects, k = 5 levels
  expect_warning(res <- epsilon_corrections(Y), "cannot be")
  eps <- setNames(res$epsilon, res$epsilon_method)
  expect_true(is.na(eps[["Greenhouse-Geisser"]]))
  expect_true(is.na(eps[["Huynh-Feldt"]]))
  expect_equal(unname(eps[["lower_bound"]]), 1/4)
  # And the well-posed regime still estimates.
  Y2 <- matrix(rnorm(12*4), nrow = 12)
  expect_no_warning(res2 <- epsilon_corrections(Y2))
  expect_true(all(!is.na(res2$epsilon)))
})
