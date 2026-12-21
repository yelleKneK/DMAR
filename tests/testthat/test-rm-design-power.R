test_that("full covariance reproduces Chapter 12 Table 12.28", {
  R <- rbind(
    c(1, 0.60, 0.54, 0.49), c(0.60, 1, 0.60, 0.54),
    c(0.54, 0.60, 1, 0.60), c(0.49, 0.54, 0.60, 1)
  )
  mu <- rbind(c(104, 108, 110, 112), c(100, 102, 102, 104))
  for (test in c("uncorrected", "lower_bound")) {
    out <- vapply(c("between", "within", "interaction"), function(effect) {
      fit <- ss_power_split_plot_anova(
        true_means = mu, true_covariance = 100*R,
        correction = test, effect = effect,
        desired_power = 0.80
      )
      n <- fit$value[1]
      previous <- ss_power_split_plot_anova(
        true_means = mu, true_covariance =
          100*R,
        correction = test, effect = effect,
        specified_n_per_group = n - 1
      )
      expect_lt(generics::tidy(previous)$power, 0.80)
      expect_gte(generics::tidy(fit)$power, 0.80)
      fit$value[fit$term == "total_N"]
    }, 0)
    expected <- if (test == "uncorrected") c(52, 30, 188) else c(52, 42, 266)
    expect_equal(unname(out), expected)
  }
})

test_that(
  "Muller-Barton GG matches ten published powers and independent simulation",
  {
    R1 <- rbind(c(1, 0.6, 0.3), c(0.6, 1, 0.6), c(0.3, 0.6, 1))
    R2 <- rbind(c(1, 0.6, 0.3), c(0.6, 1, 0.3), c(0.3, 0.3, 1))
    ms <- list(c(10, 13, 16), c(10, 16, 13))
    covs <- list(96*R1, 96*R2)
    expected <- list(
      c(0.282, 0.437, 0.569, 0.677, 0.763),
      c(0.233, 0.398, 0.555, 0.688, 0.791)
    )
    for (i in 1:2) {
      gg <- vapply(seq(10, 30, 5), function(n) {
        f <- ss_power_rm_anova(
          true_means = ms[[i]], true_covariance = covs[[i]],
          correction = "greenhouse_geisser",
          method = "unirep", specified_N = n
        )
        generics::tidy(f)$power
      }, 0)
      expect_equal(round(gg, 3), expected[[i]])
    }
    set.seed(97)
    prior <- .Random.seed
    sim <- ss_power_rm_anova(
      true_means = ms[[1]], true_covariance = covs[[1]],
      correction = "greenhouse_geisser",
      method = "simulation", specified_N = 10,
      seed = 47, G = 15000
    )
    expect_identical(prior, .Random.seed)
    # 200,000 direct raw-data runs give .2875.
    expect_lt(abs(generics::tidy(sim)$power - 0.2875), 0.018)
    expect_equal(
      sim$value[sim$term == "power_mc_se"],
      sqrt(generics::tidy(sim)$power*(1 - generics::tidy(
        sim
      )$power)/15000)
    )
    expect_error(
      ss_power_rm_anova(
        true_means = ms[[1]], true_covariance = covs[[
          1
        ]],
        correction = "greenhouse_geisser"
      ),
      class = "dmar_argument_invalid"
    )
    small <- ss_power_rm_anova(
      true_means = ms[[1]], true_covariance = covs[[1]],
      correction = "greenhouse_geisser",
      method = "simulation", specified_N = 2,
      G = 200, seed = 933
    )
    expect_true(is.finite(generics::tidy(small)$power))
  }
)

test_that("a single contrast agrees with a paired normal t power test", {
  pop <- c(3, 5)
  S <- matrix(c(9, 3, 3, 9), 2)
  ref <- stats::power.t.test(
    n = 12, delta = 2, sd = sqrt(12), type = "paired",
    strict = TRUE
  )$power
  for (tt in c("uncorrected", "lower_bound", "greenhouse_geisser")) {
    a <- ss_power_rm_anova(
      true_means = pop, true_covariance = S,
      correction = tt, specified_N = 12,
      method = if (tt == "greenhouse_geisser") "unirep"
    )
    expect_equal(generics::tidy(a)$power, ref)
  }
  expect_error(
    ss_power_rm_anova(
      true_means = c(0, 0), true_covariance = S,
      correction = "uncorrected"
    ),
    class = "dmar_argument_invalid"
  )
})


test_that("compound symmetry reproduces all five GG values on book page 746", {
  R <- 0.6*diag(3) + 0.4
  printed <- c(0.301, 0.635, 0.837, 0.934, 0.976)
  results <- vapply(seq(10, 50, 10), function(n) {
    fit <- ss_power_rm_anova(3,
      true_means = c(48, 51, 56), true_cor_matrix = R,
      true_sd = 12, correction = "greenhouse_geisser",
      method = "unirep", specified_N = n
    )
    generics::tidy(fit)$power
  }, 0)
  expect_equal(round(results, 3), printed)
})
