test_that("three correlation estimates share cases and retain their targets", {
  skip_if_not_installed("lavaan")
  b <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6),
            speed = paste0("x", 7:9))
  d <- lavaan::HolzingerSwineford1939
  x <- fa_compare_correlations(d, b)
  expect_equal(x$joint_ml, c(0.458509, 0.470534, 0.282986), tolerance = 1e-4)
  expect_equal(x$spearman_omega, c(0.4190, 0.4090, 0.2862), tolerance = 5e-4)
  expect_equal(x$local_sam, sem_sam_correlations(d, b)$estimate)
  expect_equal(x$sum_correlation,
               x$spearman_omega*sqrt(x$omega_lhs*x$omega_rhs))
  d$x1[3] <- NA_real_
  d$x9[11] <- NA_real_
  x <- fa_compare_correlations(d, b)
  expect_identical(attr(x, "rows_used"), setdiff(1:301, c(3, 11)))
  expect_equal(x$N, rep(299, 3))
})
