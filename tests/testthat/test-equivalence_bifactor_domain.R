test_that("bifactor item bounds reproduce Wang et al. Table 2", {
  skip_if_not_installed("lavaan")
  d <- holzinger_swineford
  items <- c(9L, 10L, 12L, 14L, 15L, 17L, 18L, 20L, 21L)
  d <- d[d$school == "Grant-White", items]
  names(d) <- paste0("v", 1:9)
  model <- "g =~ v1+v2+v3+v4+v5+v6+v7+v8+v9
            d1 =~ v1+v2+v3
            d2 =~ v4+v5+v6
            d3 =~ v7+v8+v9"
  fit <- lavaan::cfa(model, sample.cov = stats::cov(d),
                     sample.cov.rescale = FALSE, sample.nobs = nrow(d) - 1,
                     std.lv = TRUE, orthogonal = TRUE)
  a <- equivalence_bifactor_domain(fit, "g", bound = 0.2)
  b <- equivalence_bifactor_domain(fit, "g", bound = 0.2, mode = "ratio")
  expect_equal(round(abs(a$estimate[4]), 3), 2.511)
  expect_equal(round(a$se[4], 3), 0.250)
  expect_equal(round(abs(b$estimate[4]), 3), 1.681)
  expect_equal(round(b$se[4], 3), 0.426)
  expect_equal(b$decision[4], "noteworthy")
  expect_equal(b$status[7], "general_loading_uncertain")
  expect_true(is.na(b$ci_lower[7]))
  expect_equal(b$decision[7], "undetermined")
  expect_equal(a$e_size, pmax(abs(a$ci_lower), abs(a$ci_upper)))
  expect_error(equivalence_bifactor_domain(fit, "g", 0),
               class = "dmar_argument_invalid")
  expect_error(equivalence_bifactor_domain(fit, "z", 1), "general factor")
})
