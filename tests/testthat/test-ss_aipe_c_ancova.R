## ss_aipe_c_ancova() -- sample size for an unstandardized ANCOVA contrast.

test_that(
  "ss_aipe_c_ancova() returns a tidy data.frame with necessary_n_per_group",
  {
    res <- ss_aipe_c_ancova(
      true_var_error_anova = 1, true_cor = 0.4,
      c_weights = c(-1, 0, 1), width = 0.20
    )
    expect_s3_class(res, "data.frame")
    expect_named(res, c("term", "value", "conf_level", "result_id"))
    expect_true("necessary_n_per_group" %in% res$term)
    expect_gt(res$value[res$term == "necessary_n_per_group"], 0)
  }
)

test_that("ss_aipe_c_ancova() requires more N for tighter widths", {
  wide <- ss_aipe_c_ancova(
    true_var_error_anova = 1, true_cor = 0.4,
    c_weights = c(-1, 0, 1), width = 0.40
  )$value[1]
  tight <- ss_aipe_c_ancova(
    true_var_error_anova = 1, true_cor = 0.4,
    c_weights = c(-1, 0, 1), width = 0.10
  )$value[1]
  expect_gt(tight, wide)
})

test_that(
  base::paste0(
    "ss_aipe_c_ancova() requires fewer N when the covariate explains more ",
    "variance"
  ),
  {
    weak_rho <- ss_aipe_c_ancova(
      true_var_error_anova = 1, true_cor = 0.10,
      c_weights = c(-1, 0, 1), width = 0.20
    )$value[1]
    strong_rho <- ss_aipe_c_ancova(
      true_var_error_anova = 1, true_cor = 0.80,
      c_weights = c(-1, 0, 1), width = 0.20
    )$value[1]
    expect_gt(weak_rho, strong_rho)
  }
)

test_that(
  base::paste0(
    "ss_aipe_c_ancova() rejects both ANCOVA-and-ANOVA error specification ",
    "simultaneously"
  ),
  {
    expect_error(
      ss_aipe_c_ancova(
        true_var_error_ancova = 0.8, true_var_error_anova = 1, true_cor = 0.4,
        c_weights = c(-1, 0, 1), width = 0.20
      ),
      "do not input"
    )
  }
)

test_that(
  base::paste0(
    "ss_aipe_c_ancova() floors an impossibly wide target at the admissible ",
    "minimum"
  ),
  {
    # A huge target width must not stop the fixed-point search ("missing value
    # where TRUE/FALSE needed") by driving the error df J * (n - 1) - 1
    # negative. The smallest admissible design is n = 2 per group.
    r <- ss_aipe_c_ancova(
      true_var_error_anova = 40, true_cor = 0.22,
      c_weights = c(1, -0.5, -0.5), width = 100
    )
    expect_equal(r$value[r$term == "necessary_n_per_group"], 2)
  }
)

test_that("ss_aipe_c_ancova() validates its boundary inputs", {
  expect_error(ss_aipe_c_ancova(
    true_var_error_anova = 40, true_cor = 0.22,
    c_weights = c(1, -0.5, -0.5), width = 3,
    conf_level = 1.2
  ), "conf_level")
  expect_error(ss_aipe_c_ancova(
    true_var_error_anova = 40, true_cor = 0.22,
    c_weights = c(1, -0.5, -0.5), width = 0
  ), "width")
  expect_error(ss_aipe_c_ancova(
    true_var_error_anova = 40, true_cor = 1,
    c_weights = c(1, -0.5, -0.5), width = 3
  ), "true_cor")
  expect_error(
    ss_aipe_c_ancova(
      true_var_error_anova = -1, true_cor = 0.22,
      c_weights = c(1, -0.5, -0.5), width = 3
    ),
    "true_var_error_anova"
  )
})

test_that(
  "ss_aipe_c_ancova() plans where the fixed-point iteration does not settle",
  {
    # For wide targets the error degrees of freedom, J (n - 1) - 1, are so few
    # that the iteration does not settle; the plan is the smallest whole n of
    # at least 2 whose interval is no wider than the width, counted here
    # directly.
    oracle <- function(var_error, w, width, conf_level) {
      J <- length(w)
      for (n in 2:10000) {
        df <- J*(n - 1) - 1
        ci_width <- 2*stats::qt(1 - (1 - conf_level)/2, df)*
          sqrt(var_error*sum(w^2)/n)
        if (ci_width <= width) {
          return(n)
        }
      }
    }
    for (width in c(4, 5, 8)) {
      for (cl in c(0.90, 0.95)) {
        expect_equal(
          ss_aipe_c_ancova(
            true_var_error_ancova = 1, c_weights = c(1, -1),
            width = width, conf_level = cl
          )$value,
          oracle(1, c(1, -1), width, cl)
        )
      }
    }
    expect_equal(
      ss_aipe_c_ancova(
        true_var_error_ancova = 1, c_weights = c(1, -1),
        width = 2, conf_level = 0.95
      )$value,
      oracle(1, c(1, -1), 2, 0.95)
    )
  }
)
