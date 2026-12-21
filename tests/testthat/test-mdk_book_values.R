# Values printed in Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027).
# Designing experiments and analyzing data: A model comparison perspective
# (4th ed.). Routledge. Each check starts from the summary statistics the
# book reports and compares at the precision the book prints, with the
# printed page beside it. Every call is a closed-form or noncentral
# distribution inversion, so the file runs in well under a second.

printed <- function(x, digits) round(x, digits)
value_of <- function(x, term) x[["value"]][x[["term"]] == term]

test_that("Chapter 3: the standardized mean difference and its interval", {
  # Brown and Miller data: means 60.9 and 18.5, variances 778.41 and
  # 2756.25, 13 per group.
  d <- smd(
    mean_1 = 60.9, mean_2 = 18.5, s_1 = sqrt(778.41),
    s_2 = sqrt(2756.25), n_1 = 13, n_2 = 13
  )
  expect_equal(printed(d$value[1], 2), 1.01) # p. 111
  d_C <- smd_c(mean_T = 60.9, mean_C = 18.5, s_C = sqrt(2756.25), n_C = 13)
  expect_equal(printed(d_C$value[1], 2), 0.81) # p. 111
  d_C_unbiased <- smd_c(
    mean_T = 60.9, mean_C = 18.5, s_C = sqrt(2756.25),
    n_C = 13, unbiased = TRUE
  )
  expect_equal(printed(d_C_unbiased$value[1], 2), 0.76) # p. 112
  ci <- ci_smd(smd = d$value[1], n_1 = 13, n_2 = 13, conf_level = 0.95)
  expect_equal(
    printed(c(value_of(ci, "ci_lower"), value_of(ci, "ci_upper")), 2),
    c(0.18, 1.82) # p. 114
  )
})

test_that("Chapter 3: f, the proportion of variance, and their intervals", {
  # The mood-induction example: F(2, 27) = 24.23 with N = 30 (Table 3.4,
  # p. 98).
  f <- ci_srsnr(F_value = 24.23, df_1 = 2, df_2 = 27, N = 30)
  expect_equal(
    printed(c(value_of(f, "ci_lower"), value_of(f, "ci_upper")), 2),
    c(0.75, 1.75) # p. 116
  )
  pvaf <- ci_pvaf(F_value = 24.23, df_1 = 2, df_2 = 27, N = 30)
  expect_equal(printed(value_of(pvaf, "pvaf"), 3), 0.642) # p. 118
  expect_equal(
    printed(c(value_of(pvaf, "ci_lower"), value_of(pvaf, "ci_upper")), 3),
    c(0.362, 0.753) # p. 119
  )
})

test_that("Chapter 3: planning from the one-sided limits of f", {
  # F(1, 24) = 6.612 with N = 26 (p. 139): the median estimate of f and
  # the one-sided 80% and 66.7% lower limits.
  limit <- function(alpha_lower) {
    value_of(ci_srsnr(
      F_value = 6.612, df_1 = 1, df_2 = 24, N = 26,
      alpha_lower = alpha_lower, alpha_upper = 0
    ), "ci_lower")
  }
  # The median is 0.498850, on the rounding boundary of the printed .4988.
  expect_lt(abs(limit(0.50) - 0.4988), 1e-4) # p. 139
  expect_equal(printed(limit(0.20), 4), 0.3230) # p. 139
  expect_equal(printed(limit(0.3333), 4), 0.4088) # p. 139
  # With two groups f is half the standardized mean difference. Power .80
  # at the median estimate needs 17 per group, and 17 per group has power
  # .447 if f is the 80% lower limit (p. 139).
  plan <- ss_power_smd(true_smd = 2*0.4988, desired_power = 0.80)
  expect_identical(value_of(plan, "necessary_n_per_group"), 17)
  at_17 <- ss_power_smd(true_smd = 2*0.3230, n_1 = 17, n_2 = 17)
  expect_equal(printed(value_of(at_17, "actual_power"), 3), 0.447)
})

test_that("Chapter 4: intervals for a pairwise and a complex contrast", {
  # Table 4.1 (p. 164): means 94, 91, 92, 83 on n = 4, 6, 5, 5, and
  # MS_W = 67.375 (p. 165).
  means <- c(94, 91, 92, 83)
  n <- c(4, 6, 5, 5)
  s <- sqrt(67.375)
  pairwise <- ci_c(
    means = means, s_anova = s, c_weights = c(1, -1, 0, 0),
    n_per_group = n, N = 20
  )
  complex <- ci_c(
    means = means, s_anova = s, c_weights = c(1/3, 1/3, 1/3, -1),
    n_per_group = n, N = 20
  )
  limits <- function(x) c(value_of(x, "ci_lower"), value_of(x, "ci_upper"))
  # 3.00, -8.23 to 14.23 (p. 180).
  expect_equal(printed(value_of(pairwise, "contrast"), 2), 3.00)
  expect_equal(printed(limits(pairwise), 2), c(-8.23, 14.23))
  # 9.33 with lower limit 0.32 (p. 180). The book's upper limit, 18.34, is
  # the sum of its rounded 9.33 and 9.01; the unrounded half-width is
  # 9.017, so the upper limit is 18.35 and is not compared.
  expect_equal(printed(value_of(complex, "contrast"), 2), 9.33)
  expect_equal(printed(limits(complex)[1], 2), 0.32)
  # The standardized contrasts of Equation 4.44, .37 and 1.14 (p. 181).
  std <- vapply(list(c(1, -1, 0, 0), c(1/3, 1/3, 1/3, -1)), function(w) {
    value_of(ci_sc(
      means = means, s_anova = s, c_weights = w,
      n_per_group = n, N = 20
    ), "std_contrast")
  }, numeric(1))
  expect_equal(printed(std, 2), c(0.37, 1.14))
})
