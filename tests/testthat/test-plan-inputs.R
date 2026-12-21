test_that("CV and R squared plans retain the inputs used by the calculation", {
  a <- ss_aipe_cv(0.2, 0.21, assurance = 0.7)
  b <- ss_aipe_cv(true_mean = 10, true_sd = 2, width = 0.21, assurance = 0.7)
  expect_equal(attr(a, "planning_inputs"), attr(b, "planning_inputs"))
  expect_equal(generics::glance(a)$true_cv, 0.2)
  expect_equal(generics::tidy(a)$width, 0.21)
  r <- ss_aipe_R2(0.12, width = 0.5, p = 3, method = "analytic")
  expect_equal(generics::glance(r)$p, 3)
  expect_equal(generics::glance(r)$true_R2, 0.12)
  expect_equal(generics::tidy(r)$width, 0.5)
})

test_that(
  "equivalent ANCOVA inputs retain their effective design in reporting",
  {
    a <- ss_aipe_c_ancova(
      true_var_error_anova = 4, true_cor = 0.5,
      c_weights = c(-1, 1), width = 1
    )
    b <- ss_aipe_c_ancova(
      true_var_error_ancova = 3, c_weights = c(-1, 1),
      width = 1
    )
    expect_equal(attr(a, "planning_inputs"), attr(b, "planning_inputs"))
    expect_equal(generics::glance(a)$true_var_error_ancova, 3)
    expect_equal(generics::tidy(a)$width, 1)
    expect_equal(attr(a, "planning_inputs")$c_weights, c(-1, 1))
    expect_false("c_weights" %in% names(generics::glance(a)))
    expect_type(a$value, "double")
  }
)
