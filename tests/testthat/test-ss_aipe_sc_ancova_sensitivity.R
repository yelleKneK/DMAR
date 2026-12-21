test_that(
  base::paste0(
    "ss_aipe_sc_ancova_sensitivity() plans through the planner's assurance ",
    "method"
  ),
  {
    expect_identical(
      formals(ss_aipe_sc_ancova_sensitivity)[["method"]],
      "analytic"
    )
    for (div in c("s_ancova", "s_anova")) {
      for (m in list(NULL, "analytic", "simulation")) {
        res <- do.call(ss_aipe_sc_ancova_sensitivity, c(list(
          true_std_contrast = 0.5, supposed_std_contrast = 0.5, c_weights = c(
            1,
            -1
          ),
          width = 0.5, true_cor = 0.5, divisor = div, assurance = 0.8, G = 3,
          progress = FALSE, seed = 1
        ), if (!is.null(m)) list(method = m)))
        planned <- do.call(ss_aipe_sc_ancova, c(
          list(
            true_std_contrast = 0.5, true_cor = 0.5, divisor = div,
            c_weights = c(1, -1), width = 0.5, assurance = 0.8, seed = 1
          ),
          if (!is.null(m)) list(method = m)
        ))
        v <- stats::setNames(res$value, res$term)
        expect_identical(unname(v["n_per_group"]), planned$value[1])
        expect_identical(unname(v["assurance"]), 0.8)
        expect_identical(attr(res, "planning_method", exact = TRUE),
                         if (is.null(m)) "simulation" else m)
      }
    }
    # The published plan is available explicitly.
    res <- ss_aipe_sc_ancova_sensitivity(
      true_std_contrast = 0.5, supposed_std_contrast = 0.5, c_weights = c(
        1, -1
      ),
      width = 0.5, true_cor = 0.5, divisor = "s_anova", assurance = 0.8, G = 3,
      progress = FALSE, seed = 1, method = "analytic"
    )
    expect_identical(res$value[res$term == "n_per_group"], 98)
    # It is not used with a specified sample size.
    res <- ss_aipe_sc_ancova_sensitivity(
      true_std_contrast = 0.5, specified_n_per_group = 20, c_weights = c(1, -1),
      width = 0.5, true_cor = 0.5, G = 3, progress = FALSE, seed = 1
    )
    expect_identical(res$value[res$term == "n_per_group"], 20)
    expect_null(attr(res, "planning_method", exact = TRUE))
    err <- tryCatch(
      ss_aipe_sc_ancova_sensitivity(
        true_std_contrast = 0.5, specified_n_per_group = 20,
        c_weights = c(1, -1),
        width = 0.5, true_cor = 0.5, G = 3, progress = FALSE, method =
          "simulation"
      ),
      error = function(e) e
    )
    expect_s3_class(err, "dmar_argument_invalid")
    expect_identical(err$arg, "method")
  }
)

test_that(
  "ss_aipe_sc_ancova_sensitivity() plans with assurance without a warning",
  {
    for (m in c("analytic", "simulation")) {
      expect_no_warning(ss_aipe_sc_ancova_sensitivity(
        true_std_contrast = 0.5, supposed_std_contrast = 0.5, c_weights = c(
          1,
          -1
        ),
        width = 0.5, true_cor = 0.5, divisor = "s_anova", assurance = 0.8,
        G = 3,
        progress = FALSE, seed = 1, method = m
      ))
    }
  }
)

test_that("ANCOVA sensitivity uses the requested mean-width planner", {
  args <- list(true_std_contrast = 0, supposed_std_contrast = 0,
               c_weights = c(1, -1), width = 0.5, true_cor = 0.4,
               G = 3L, seed = 113L, progress = FALSE)
  analytic <- do.call(ss_aipe_sc_ancova_sensitivity, args)
  simulated <- do.call(ss_aipe_sc_ancova_sensitivity,
                       c(args, list(method = "simulation")))
  group_size <- function(x) x[["value"]][x[["term"]] == "n_per_group"]
  expect_identical(group_size(analytic), 123)
  expect_identical(group_size(simulated), 124)
  expect_identical(attr(analytic, "planning_method"), "analytic")
  expect_identical(attr(simulated, "planning_method"), "simulation")
})
