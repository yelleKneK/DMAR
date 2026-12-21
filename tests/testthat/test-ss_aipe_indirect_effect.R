# The closed-form width the planner inverts, recomputed independently:
# Wald width from the delta method standard error, with the b-hat
# variance carrying the 1/(1 - a^2) variance inflation factor for the
# correlation between M and X in the Y equation.
.wald_width <- function(n, a, b, conf_level = 0.95) {
  z <- stats::qnorm(1 - (1 - conf_level)/2)
  var_a <- (1 - a^2)/(n - 2)
  var_b <- (1 - b^2)/((n - 3)*(1 - a^2))
  2*z*sqrt((a^2)*var_b + (b^2)*var_a)
}

test_that(
  base::paste0(
    "ss_aipe_indirect_effect() closed form returns documented rows and the ",
    "minimal N"
  ),
  {
    res <- ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.40,
      true_std_reg_coef_b = 0.40, width = 0.20
    )
    expect_identical(
      res$term,
      c(
        "necessary_N", "expected_width", "true_std_reg_coef_a",
        "true_std_reg_coef_b", "true_std_indirect_effect",
        "width", "conf_level"
      )
    )
    expect_identical(attr(res, "ci_method"), "wald")
    N <- res$value[res$term == "necessary_N"]
    expect_equal(N, 116)
    expect_equal(res$value[res$term == "expected_width"],
      .wald_width(116, 0.40, 0.40),
      tolerance = 1e-12
    )
    # Minimality: the returned N meets the target and N - 1 does not.
    expect_lte(.wald_width(N, 0.40, 0.40), 0.20)
    expect_gt(.wald_width(N - 1, 0.40, 0.40), 0.20)
  }
)

# On CRAN the file stops here, after the anchor above; the blocks below run
# in the full local suite (see cran_files in tests/testthat.R).
skip_on_cran()

test_that(
  base::paste0(
    "ss_aipe_indirect_effect() closed form carries the variance inflation ",
    "factor for a"
  ),
  {
    # The b-hat variance grows with |a| through 1/(1 - a^2), so a larger |a|
    # with everything else fixed must not be planned as if b-hat were estimated
    # from an orthogonal design. These anchors also pin the planning variance
    # with that factor, without which the planner would return N = 159 and N =
    # 339 here.
    res_6 <- ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.60,
      true_std_reg_coef_b = 0.40, width = 0.20
    )
    expect_equal(res_6$value[res_6$term == "necessary_N"], 224)
    res_7 <- ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.70,
      true_std_reg_coef_b = 0.30, width = 0.15
    )
    expect_equal(res_7$value[res_7$term == "necessary_N"], 632)
  }
)

test_that(
  base::paste0(
    "ss_aipe_indirect_effect() closed form delivers the target width in ",
    "simulation"
  ),
  {
    skip_on_cran()
    res <- ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.60,
      true_std_reg_coef_b = 0.40, width = 0.20
    )
    N <- res$value[res$term == "necessary_N"]
    withr::local_seed(42)
    sens <- ss_aipe_indirect_effect_sensitivity(
      true_std_reg_coef_a = 0.60, true_std_reg_coef_b = 0.40, specified_N = N,
      width = 0.20,
      ci_method = "wald", G = 400, progress = FALSE
    )
    med <- sens$value[sens$term == "median_ci_width"]
    expect_lt(abs(med - 0.20), 0.20*0.04)
  }
)

test_that(
  base::paste0(
    "ss_aipe_indirect_effect() Monte Carlo path is reproducible and ",
    "coherent with the closed form"
  ),
  {
    skip_on_cran()
    res <- ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.40, true_std_reg_coef_b = 0.40, width = 0.30,
      ci_method = "monte_carlo",
      G = 200, D = 1000, seed = 113
    )
    expect_identical(attr(res, "ci_method"), "monte_carlo")
    expect_identical(
      res$term,
      c(
        "necessary_N", "expected_width", "true_std_reg_coef_a",
        "true_std_reg_coef_b", "true_std_indirect_effect",
        "width", "conf_level"
      )
    )
    expect_lte(res$value[res$term == "expected_width"], 0.30)
    # Same seed, same plan.
    res_2 <- ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.40, true_std_reg_coef_b = 0.40, width = 0.30,
      ci_method = "monte_carlo",
      G = 200, D = 1000, seed = 113
    )
    expect_identical(res$value, res_2$value)
    # The Monte Carlo interval is a little wider than the Wald interval,
    # so its plan sits at or modestly above the closed-form answer.
    N_cf <- ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.40,
      true_std_reg_coef_b = 0.40, width = 0.30
    )
    N_cf <- N_cf$value[N_cf$term == "necessary_N"]
    N_mc <- res$value[res$term == "necessary_N"]
    expect_gte(N_mc, N_cf)
    expect_lte(N_mc, N_cf + 20)
  }
)

test_that(
  "ss_aipe_indirect_effect() Monte Carlo plan delivers the target median width",
  {
    skip_on_cran()
    res <- ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.40, true_std_reg_coef_b = 0.40, width = 0.30,
      ci_method = "monte_carlo",
      G = 200, D = 1000, seed = 113
    )
    N <- res$value[res$term == "necessary_N"]
    withr::local_seed(42)
    sens <- ss_aipe_indirect_effect_sensitivity(
      true_std_reg_coef_a = 0.40, true_std_reg_coef_b = 0.40, specified_N = N,
      width = 0.30,
      ci_method = "monte_carlo", D = 1000, G = 400, progress = FALSE
    )
    med <- sens$value[sens$term == "median_ci_width"]
    expect_lt(abs(med - 0.30), 0.30*0.05)
  }
)

test_that(
  base::paste0(
    "ss_aipe_indirect_effect() restores the caller's random number ",
    "generator state"
  ),
  {
    skip_on_cran()
    withr::local_seed(1)
    reference <- stats::runif(1)
    withr::local_seed(1)
    invisible(ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.40, true_std_reg_coef_b = 0.40, width = 0.35,
      ci_method = "monte_carlo",
      G = 20, D = 400, seed = 5
    ))
    expect_identical(stats::runif(1), reference)
  }
)

test_that("ss_aipe_indirect_effect() rejects bad inputs", {
  expect_error(
    ss_aipe_indirect_effect(
      true_std_reg_coef_a = 1.2, true_std_reg_coef_b =
        0.4, width = 0.2
    ),
    "in \\(-1, 1\\)"
  )
  expect_error(
    ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.4, true_std_reg_coef_b =
        0.4, width = 0
    ),
    "positive"
  )
  expect_error(
    ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.4, true_std_reg_coef_b = 0.4, width = 0.2,
      method = "sobel"
    ),
    "analytic"
  )
  expect_error(
    ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.4, true_std_reg_coef_b = 0.4, width = 0.2,
      ci_method = "monte_carlo", G = 5
    ),
    "'G'"
  )
  # The Monte Carlo interval needs 400 draws at the 95 percent level; the
  # closed form draws nothing and refuses an explicitly supplied count.
  expect_error(
    ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.4, true_std_reg_coef_b = 0.4, width = 0.2,
      ci_method = "monte_carlo", D = 50
    ),
    class = "dmar_count_invalid"
  )
  expect_error(
    ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.4, true_std_reg_coef_b = 0.4, width = 0.2,
      ci_method = "monte_carlo", D = 2.5
    ),
    class = "dmar_count_invalid"
  )
  expect_error(
    ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.4,
      true_std_reg_coef_b = 0.4,
      width = 0.2, D = 50
    ),
    class = "dmar_argument_invalid"
  )
  expect_error(
    ss_aipe_indirect_effect(
      true_std_reg_coef_a = 0.4, true_std_reg_coef_b = 0.4, width = 0.001,
      max_N = 500
    ),
    "max_N"
  )
})

test_that(
  "simulation can plan for the same Wald interval as the analytic method",
  {
    args <- list(
      true_std_reg_coef_a = 0.4, true_std_reg_coef_b = 0.3,
      width = 0.4, ci_method = "wald"
    )
    analytic <- do.call(ss_aipe_indirect_effect, args)
    sim <- do.call(
      ss_aipe_indirect_effect,
      c(args, list(method = "simulation", G = 50L, seed = 113L))
    )
    expect_identical(attr(analytic, "planning_method"), "analytic")
    expect_identical(attr(sim, "planning_method"), "simulation")
    expect_identical(attr(analytic, "ci_method"), attr(sim, "ci_method"))
    expect_lte(sim[["value"]][sim[["term"]] == "expected_width"], 0.4)
    expect_error(
      ss_aipe_indirect_effect(
        0.4, 0.3, 0.4, method = "analytic", ci_method = "monte_carlo"
      ),
      class = "dmar_argument_invalid"
    )
    expect_error(
      ss_aipe_indirect_effect_sensitivity(
        0.4, 0.3, width = 0.4, specified_N = 50, method = "simulation"
      ),
      class = "dmar_argument_invalid"
    )
  }
)
