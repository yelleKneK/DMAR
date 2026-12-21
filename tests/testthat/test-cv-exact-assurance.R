test_that("exact CV assurance matches independent sampling probabilities", {
  # Long-double Boost noncentral t, jointly solving both endpoint equations.
  cases <- rbind(
    c(0.22, 0.09, 0.60, 0.025, 0.025, 58, 0.58656601750, 0.62117029204),
    c(0.25, 0.10, 0.99, 0.005, 0.005, 137, 0.9898059, 0.9914283),
    c(2, 4, 0.70, 0.025, 0.025, 68, 0.6982023, 0.7058122),
    c(0.20, 0.25, 0.80, 0, 0.05, 74, 0.7999100, 0.8051909),
    c(5, 1000, 0.15, 0.025, 0.025, 24, 0.14756521813, 0.15256383974),
    c(0.60, 0.70, 0.70, 0.01, 0.09, 13, 0.66958491471, 0.71901328887)
  )
  for (i in seq_len(nrow(cases))) {
    x <- cases[i, ]
    result <- ss_aipe_cv(x[1], x[2], NULL, assurance = x[3],
                         alpha_lower = x[4], alpha_upper = x[5],
                         assurance_method = "exact")
    run <- attr(result, "assurance_details")
    expect_equal(result$value, x[6])
    expect_lt(max(abs(c(run$previous, run$attained) - x[7:8])), 1e-7)
    expect_lt(run$previous, run$target)
    expect_gte(run$attained, run$target)
    expect_identical(run$denominator, "all generated samples")
  }
  expect_equal(ss_aipe_cv(0.22, 0.09, assurance = 0.60)$value, 57)
  expect_error(ss_aipe_cv(0.2, 0.2, assurance_method = "exact"),
               class = "dmar_argument_invalid")
  expect_error(ss_aipe_cv(0.2, 0.19, NULL, 0.05, alpha_lower = 0,
                          alpha_upper = 0.05, assurance_method = "exact"),
               class = "dmar_argument_invalid")
  boundary <- ss_aipe_cv(0.2, 0.2, NULL, 0.05, alpha_lower = 0,
                         alpha_upper = 0.05, assurance_method = "exact")
  expect_equal(boundary$value, 4)
  expect_identical(attr(boundary, "assurance_details")$attained, 0.05)
  expect_true(is.na(attr(boundary, "assurance_details")$previous))
})

test_that("exact CV sensitivity counts all samples and uses its planned size", {
  fit <- suppressWarnings(ss_aipe_cv_sensitivity(
    true_cv = 5, supposed_cv = 5, width = 1000, assurance = 0.15,
    seed = 502, G = 100, assurance_method = "exact"
  ))
  expect_equal(fit$value[fit$term == "total_N"], 24)
  sim <- attr(fit, "simulation")
  expect_gt(sim$failed, 0)
  expect_gt(sim$n_infinite_width, 0)
  expect_equal(sim$unconditional_width_probability,
               sim$width_target_probability*sim$returned/sim$attempted)
})
