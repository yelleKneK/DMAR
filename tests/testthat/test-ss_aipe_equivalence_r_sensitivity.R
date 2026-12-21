test_that(
  base::paste0(
    "ss_aipe_equivalence_r_sensitivity() reports pct_equivalent inside the ",
    "bounds"
  ),
  {
    skip_on_cran()
    withr::local_seed(113)
    res <- ss_aipe_equivalence_r_sensitivity(
      true_cor = 0, supposed_cor = 0, width = 0.30,
      cor_upper = 0.20,
      G = 60, progress = FALSE
    )
    expect_s3_class(res, "data.frame")
    expect_named(res, c("term", "value", "conf_level", "result_id"))
    expect_true(all(c(
      "mean_r", "mean_ci_width", "pct_equivalent",
      "total_N"
    ) %in% res$term))
    p_eq <- res$value[res$term == "pct_equivalent"]
    expect_gte(p_eq, 0)
    expect_lte(p_eq, 1)
  }
)

test_that(
  "ss_aipe_equivalence_r_sensitivity maps alpha to (1 - conf_level)/2",
  {
    skip_on_cran()
    # The planner sizes the width of the interval at conf_level, the
    # interval the simulation scores with ci_r(), so the resolved sample
    # size must equal the planner's at the same conf_level.
    for (cl in c(0.90, 0.95, 0.99)) {
      oracle <- ss_aipe_equivalence_r(
        true_cor = 0, width = 0.20,
        conf_level = cl
      )
      oracle_N <- oracle$value[oracle$term == "necessary_N"]
      s <- ss_aipe_equivalence_r_sensitivity(
        true_cor = 0, supposed_cor = 0,
        width = 0.20, cor_upper = 0.20,
        conf_level = cl, G = 1
      )
      expect_equal(s$value[s$term == "total_N"], oracle_N)
    }
  }
)

test_that("ss_aipe_equivalence_r_sensitivity() validates its inputs", {
  expect_error(
    ss_aipe_equivalence_r_sensitivity(width = 0.2),
    "either 'supposed_cor' or 'specified_N'"
  )
  expect_error(
    ss_aipe_equivalence_r_sensitivity(
      supposed_cor = 0, specified_N = 50,
      width = 0.2
    ),
    "but not both"
  )
  expect_error(
    ss_aipe_equivalence_r_sensitivity(supposed_cor = 0, width = 0.2),
    "'cor_upper' must be specified"
  )
  expect_error(
    ss_aipe_equivalence_r_sensitivity(
      supposed_cor = 0, width = 0.2,
      cor_upper = 1.2
    ),
    "must be in \\(0, 1\\)"
  )
})
