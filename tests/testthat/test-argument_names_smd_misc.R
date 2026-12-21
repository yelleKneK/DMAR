# The standardized mean difference, equivalence, means, conversion and
# multilevel sensitivity functions use English quantity names. The prefixes
# true_, supposed_ and null_ mark population values, assumptions in sensitivity
# analysis and null hypotheses. Bounds have explicit directions. Unsupported
# names must fail even if R would otherwise partially match them or pass them
# through dots, as with n in bayes_one_sample_t() and mu_0 in ci_mahalanobis().
# The unsupported names are passed to do.call() as data.

unused <- function(f, args, info = NULL) {
  expect_error(do.call(f, args), "unused argument", info = info)
}

test_that("each function exposes only its documented argument names", {
  argument_names <- list(
    # The unsupported name n is the first letter of null_mean, so R would match
    # it; the function reads it from the call and refuses it (tested below).
    bayes_one_sample_t = list(
      documented = c("null_mean", "N"), unsupported = "mu_0",
      partial = "n"
    ),
    ci_mahalanobis = list(documented = "null_mean", unsupported = "mu_0"),
    convert_delta_lambda = list(documented = "smd", unsupported = "delta"),
    convert_lambda_delta = list(documented = "ncp", unsupported = "lambda"),
    convert_lambda_R2 = list(documented = "ncp", unsupported = "lambda"),
    equivalence_proportion_paired = list(
      documented = c("prop_diff_lower", "prop_diff_upper"),
      unsupported = c("delta_lower", "delta_upper")
    ),
    equivalence_smd = list(
      documented = c("smd_lower", "smd_upper"),
      unsupported = c("delta_lower", "delta_upper")
    ),
    expected_smd = list(documented = "true_smd", unsupported = "delta"),
    plot_equivalence = list(
      documented = c("effect_lower", "effect_upper"),
      unsupported = c("delta_lower", "delta_upper")
    ),
    power_density_equivalence_md = list(
      documented = c("lower_bound", "upper_bound", "true_effect", "df_error"),
      unsupported = c("theta1", "theta2", "diff", "nu", "power_sigma", "sigma")
    ),
    power_equivalence_md = list(
      documented = c("lower_bound", "upper_bound", "true_effect", "df_error"),
      unsupported = c("ltheta1", "ltheta2", "ldiff", "nu", "sigma")
    ),
    power_equivalence_md_plot = list(
      documented = c("lower_bound", "upper_bound", "df_error"),
      unsupported = c("theta1", "theta2", "nu", "sigma")
    ),
    ss_aipe_cliff_delta_sensitivity = list(
      documented = "supposed_delta",
      unsupported = "estimated_delta"
    ),
    ss_aipe_cv_sensitivity = list(
      documented = "supposed_cv",
      unsupported = c("estimated_cv", "mean")
    ),
    ss_aipe_equivalence_smd_sensitivity = list(
      documented = c("supposed_smd", "smd_lower", "smd_upper"),
      unsupported = c(
        "estimated_smd", "delta_lower", "delta_upper", "n_per_group"
      )
    ),
    ss_aipe_mean_sensitivity = list(
      documented = "supposed_sd", unsupported = "estimated_sd"
    ),
    ss_aipe_omega_squared_sensitivity = list(
      documented = "supposed_omega_squared",
      unsupported = "estimated_omega_squared"
    ),
    ss_aipe_sm_sensitivity = list(
      documented = "supposed_sm",
      unsupported = c("estimated_sm", "desired_width")
    ),
    ss_aipe_smd_sensitivity = list(
      documented = "supposed_smd",
      unsupported = c(
        "estimated_smd", "estimated_delta", "true_delta",
        "desired_width", "n_per_group"
      )
    ),
    summary_t_test = list(documented = "null_mean_diff", unsupported = "mu"),
    var_smd = list(documented = "true_smd", unsupported = "delta"),
    var_cv = list(documented = "true_cv", unsupported = "cv"),
    welch_t = list(documented = "null_mean_diff", unsupported = "mu"),
    var_omega_squared = list(
      documented = "true_omega_squared",
      unsupported = "population_omega_squared"
    ),
    ss_aipe_crossed_sensitivity = list(
      documented = c(
        "supposed_var_unit", "supposed_var_rater",
        "supposed_var_residual"
      ),
      unsupported = c(
        "estimated_var_unit", "estimated_var_rater",
        "estimated_var_residual"
      )
    ),
    ss_aipe_icc_sensitivity = list(
      documented = "supposed_icc",
      unsupported = c("estimated_icc", "estimated_rho", "true_rho", "k")
    ),
    ss_aipe_mixed_effects_sensitivity = list(
      documented = c(
        "supposed_total_var", "supposed_var_X", "supposed_icc",
        "supposed_icc_X", "true_reg_coef"
      ),
      unsupported = c(
        "estimated_total_var", "estimated_var_X", "estimated_icc",
        "estimated_icc_X", "true_beta", "true_sigma2_y",
        "estimated_sigma2_y", "true_sigma2_x", "estimated_sigma2_x",
        "specified_K"
      )
    )
  )
  for (fn in names(argument_names)) {
    fm <- names(formals(get(fn)))
    expect_true(all(argument_names[[fn]]$documented %in% fm), info = fn)
    expect_false(any(c(
      argument_names[[fn]]$unsupported,
      argument_names[[fn]]$partial
    ) %in% fm), info = fn)
    # No unsupported name is the beginning of a documented one, so R does
    # not match it partially to another argument.
    for (arg in argument_names[[fn]]$unsupported) {
      expect_false(any(startsWith(fm, arg)), info = paste(fn, arg))
    }
    # A name that is the beginning of a documented one would be matched by
    # R; the function refuses it by name instead.
    for (arg in argument_names[[fn]]$partial) {
      expect_true(any(startsWith(fm, arg)), info = paste(fn, arg))
    }
  }
})

test_that("bayes_one_sample_t() refuses n, which R would match to null_mean", {
  withr::local_seed(1)
  dat <- stats::rnorm(25, 0.3)
  # With warnPartialMatchArgs, R can warn before the function rejects the
  # unsupported partial match. Check the refusal.
  err <- expect_error(
    suppressWarnings(
      do.call(bayes_one_sample_t, list(mean = 0.5, sd = 1, n = 30))
    ),
    "N = ",
    class = "dmar_argument_invalid"
  )
  expect_identical(err$arg, "n")
  expect_match(conditionMessage(err), "'n' is not an argument", fixed = TRUE)
  # Raw data with n: without the check R would take n as null_mean and
  # return an analysis against a comparison value of 25.
  err <- expect_error(
    suppressWarnings(
      do.call(bayes_one_sample_t, list(x = dat, n = 25))
    ),
    class = "dmar_argument_invalid"
  )
  expect_identical(err$arg, "n")
  # Written directly in the call rather than built.
  expect_error(suppressWarnings(bayes_one_sample_t(dat, n = 25)),
    class = "dmar_argument_invalid"
  )
  # The documented names run.
  a <- bayes_one_sample_t(mean = 0.5, sd = 1, N = 30)
  expect_identical(a$value[a$term == "N"], 30)
  b <- bayes_one_sample_t(x = dat, null_mean = 0)
  expect_identical(b$value, bayes_one_sample_t(x = dat)$value)
  # bayes_paired_t(), which calls it, is not affected.
  expect_identical(
    bayes_paired_t(x = dat, y = dat/2)$value,
    bayes_one_sample_t(dat - dat/2)$value
  )
})

test_that("unsupported argument names are refused", {
  unused(bayes_one_sample_t, list(x = c(1, 2, 3), mu_0 = 0))
  unused(convert_delta_lambda, list(delta = 0.5, n_1 = 20, n_2 = 20))
  unused(convert_lambda_delta, list(lambda = 2, n_1 = 20, n_2 = 20))
  unused(convert_lambda_R2, list(lambda = 5, N = 100))
  unused(
    equivalence_proportion_paired,
    list(n_10 = 32, n_01 = 27, N = 344, delta_lower = 0.05)
  )
  unused(
    equivalence_proportion_paired,
    list(n_10 = 32, n_01 = 27, N = 344, delta_upper = 0.05)
  )
  unused(equivalence_smd, list(
    smd = 0.1, n_1 = 50, n_2 = 50, delta_upper =
      0.5
  ))
  unused(equivalence_smd, list(
    smd = 0.1, n_1 = 50, n_2 = 50, delta_lower = 0.5,
    smd_upper = 0.5
  ))
  unused(expected_smd, list(delta = 0.5, n_1 = 10))
  unused(var_smd, list(delta = 0.5, n_1 = 20))
  unused(var_cv, list(cv = 0.2, N = 30))
  unused(plot_equivalence, list(
    estimate = 1, lower = 0, upper = 2,
    delta_upper = 5
  ))
  unused(plot_equivalence, list(
    estimate = 1, lower = 0, upper = 2,
    delta_lower = 5, effect_upper = 5
  ))
  for (arg in c("ltheta1", "ltheta2", "ldiff", "nu", "sigma")) {
    unused(power_equivalence_md,
      c(
        list(alpha_level = 0.05, logscale = FALSE),
        stats::setNames(list(0.2), arg)
      ),
      info = arg
    )
  }
  for (arg in c("theta1", "theta2", "diff", "nu", "power_sigma", "sigma")) {
    unused(power_density_equivalence_md,
      c(
        list(sd_values = 0.1, alpha_level = 0.05),
        stats::setNames(list(0.2), arg)
      ),
      info = arg
    )
  }
  for (arg in c("theta1", "theta2", "nu", "sigma")) {
    unused(power_equivalence_md_plot,
      c(
        list(alpha_level = 0.05, logscale = FALSE),
        stats::setNames(list(0.2), arg)
      ),
      info = arg
    )
  }
  unused(summary_t_test, list(
    mean_1 = 10, sd_1 = 2, n_1 = 20, mean_2 = 9,
    sd_2 = 2, n_2 = 20, mu = 0
  ))
  unused(welch_t, list(x = c(1, 2, 3, 5), y = c(2, 4, 4, 6), mu = 0))
  unused(var_omega_squared, list(
    population_omega_squared = 0.1,
    df_effect = 2, df_error = 57, N = 60
  ))
  delta_error <- tryCatch(
    ss_aipe_cliff_delta_sensitivity(
      true_delta = 0.3, estimated_delta = 0.3, width = 0.3, G = 2
    ),
    error = identity
  )
  expect_s3_class(delta_error, "dmar_argument_invalid")
  expect_identical(delta_error$arg, "estimated_delta")
  for (arg in c("estimated_cv", "mean")) {
    unused(ss_aipe_cv_sensitivity,
      c(
        list(true_cv = 0.25, width = 0.1, G = 2),
        stats::setNames(list(0.25), arg)
      ),
      info = arg
    )
  }
  for (arg in c("estimated_smd", "delta_lower", "delta_upper", "n_per_group")) {
    unused(ss_aipe_equivalence_smd_sensitivity,
      c(
        list(true_smd = 0, width = 0.3, G = 2),
        stats::setNames(list(0.2), arg)
      ),
      info = arg
    )
  }
  unused(
    ss_aipe_mean_sensitivity,
    list(true_sd = 10, estimated_sd = 10, width = 4, G = 2)
  )
  unused(
    ss_aipe_omega_squared_sensitivity,
    list(
      true_omega_squared = 0.1, estimated_omega_squared = 0.1,
      df_effect = 2, width = 0.1, G = 2
    )
  )
  for (arg in c("estimated_sm", "desired_width")) {
    unused(ss_aipe_sm_sensitivity,
      c(list(true_sm = 1.5, G = 2), stats::setNames(list(0.5), arg)),
      info = arg
    )
  }
  for (arg in c(
    "estimated_smd", "estimated_delta", "true_delta",
    "desired_width", "n_per_group"
  )) {
    unused(ss_aipe_smd_sensitivity,
      c(list(true_smd = 0.5, G = 2), stats::setNames(list(0.5), arg)),
      info = arg
    )
  }
  unused(
    ss_aipe_crossed_sensitivity,
    list(
      true_var_unit = 0.5, true_var_rater = 0.1, true_var_residual = 0.4,
      estimated_var_unit = 0.5, estimated_var_rater = 0.1,
      estimated_var_residual = 0.4, width = 0.4, G = 2
    )
  )
  for (arg in c("estimated_icc", "estimated_rho", "true_rho", "k")) {
    unused(ss_aipe_icc_sensitivity,
      c(
        list(true_icc = 0.7, n_raters = 3, width = 0.4, G = 2),
        stats::setNames(list(0.7), arg)
      ),
      info = arg
    )
  }
  for (arg in c(
    "estimated_total_var", "estimated_var_X", "estimated_icc",
    "estimated_icc_X", "true_beta", "true_sigma2_y",
    "estimated_sigma2_y", "true_sigma2_x", "estimated_sigma2_x",
    "specified_K"
  )) {
    unused(ss_aipe_mixed_effects_sensitivity,
      c(list(
        true_total_var = 1, true_var_X = 1, true_icc = 0.1,
        width = 0.4, G = 2
      ), stats::setNames(list(0.1), arg)),
      info = arg
    )
  }
})

test_that(
  "ci_mahalanobis() refuses mu_0, which its ... would otherwise pass on",
  {
    withr::local_seed(113)
    g <- matrix(stats::rnorm(60, mean = 1), 20, 3)
    err <- expect_error(
      do.call(
        ci_mahalanobis,
        list(group_1 = g, mu_0 = c(0, 0, 0))
      ),
      "null_mean",
      class = "dmar_argument_invalid"
    )
    expect_identical(err$arg, "mu_0")
    # Under null_mean the value is used.
    a <- ci_mahalanobis(group_1 = g, null_mean = c(0, 0, 0))
    b <- ci_mahalanobis(group_1 = g, null_mean = c(0.2, 0.2, 0.2))
    expect_false(isTRUE(all.equal(a$D2, b$D2)))
  }
)

test_that("the rows that echo an input take its documented name", {
  eq <- equivalence_smd(
    smd = 0.1, n_1 = 50, n_2 = 50, smd_lower = 0.4,
    smd_upper = 0.5
  )
  expect_identical(eq$value[eq$term == "smd_lower"], -0.4)
  expect_identical(eq$value[eq$term == "smd_upper"], 0.5)
  expect_false(any(c("delta_lower", "delta_upper") %in% eq$term))

  pp <- equivalence_proportion_paired(
    n_10 = 32, n_01 = 27, N = 344,
    prop_diff_lower = 0.05,
    prop_diff_upper = 0.08
  )
  expect_identical(pp$value[pp$term == "prop_diff_lower"], -0.05)
  expect_identical(pp$value[pp$term == "prop_diff_upper"], 0.08)
  expect_false(any(c("delta_lower", "delta_upper") %in% pp$term))

  es <- expected_smd(true_smd = c(0.2, 0.5), n_1 = 20)
  expect_identical(names(es)[1], "true_smd")
  expect_identical(es$true_smd, c(0.2, 0.5))
  expect_false("delta" %in% names(es))
  # A whole true_smd prints to the decimals of the rest.
  expect_identical(
    format(expected_smd(true_smd = 1, n_1 = 20))$true_smd,
    "1.000"
  )

  echoes <- list(
    ss_aipe_smd_sensitivity = list(
      call = quote(ss_aipe_smd_sensitivity(
        true_smd = 0.5, supposed_smd = 0.5,
        width = 0.8, G = 2, seed = 1
      )),
      documented = "supposed_smd",
      unsupported = c("estimated_smd", "estimated_delta")
    ),
    ss_aipe_cliff_delta_sensitivity = list(
      call = quote(ss_aipe_cliff_delta_sensitivity(
        true_delta = 0.3, supposed_delta = 0.3, width = 0.5, G = 2, seed = 1
      )),
      documented = "supposed_delta", unsupported = "estimated_delta"
    ),
    ss_aipe_cv_sensitivity = list(
      call = quote(ss_aipe_cv_sensitivity(
        true_cv = 0.25, supposed_cv = 0.25,
        width = 0.2, G = 2, seed = 1
      )),
      documented = "supposed_cv", unsupported = "estimated_cv"
    ),
    ss_aipe_equivalence_smd_sensitivity = list(
      call = quote(ss_aipe_equivalence_smd_sensitivity(
        true_smd = 0, supposed_smd = 0, width = 0.6, smd_lower = 0.4,
        smd_upper = 0.5, G = 2, seed = 1
      )),
      documented = c("supposed_smd", "smd_lower", "smd_upper"),
      unsupported = c("estimated_smd", "delta_lower", "delta_upper")
    ),
    ss_aipe_mean_sensitivity = list(
      call = quote(ss_aipe_mean_sensitivity(
        true_sd = 2, supposed_sd = 2,
        width = 1, G = 2, seed = 1
      )),
      documented = "supposed_sd", unsupported = "estimated_sd"
    ),
    ss_aipe_omega_squared_sensitivity = list(
      call = quote(ss_aipe_omega_squared_sensitivity(
        true_omega_squared = 0.2, supposed_omega_squared = 0.2, df_effect = 2,
        width = 0.3, G = 2, seed = 1
      )),
      documented = "supposed_omega_squared",
      unsupported = "estimated_omega_squared"
    ),
    ss_aipe_sm_sensitivity = list(
      call = quote(ss_aipe_sm_sensitivity(
        true_sm = 5, supposed_sm = 5,
        width = 1, G = 2, seed = 1,
        progress = FALSE
      )),
      documented = "supposed_sm", unsupported = "estimated_sm"
    ),
    ss_aipe_crossed_sensitivity = list(
      call = quote(ss_aipe_crossed_sensitivity(
        true_var_unit = 0.5, true_var_rater = 0.1, true_var_residual = 0.4,
        supposed_var_unit = 0.5, supposed_var_rater = 0.1,
        supposed_var_residual = 0.4, width = 0.6, G = 2, seed = 1
      )),
      documented = c(
        "supposed_var_unit", "supposed_var_rater",
        "supposed_var_residual"
      ),
      unsupported = c(
        "estimated_var_unit", "estimated_var_rater",
        "estimated_var_residual"
      )
    ),
    ss_aipe_icc_sensitivity = list(
      call = quote(ss_aipe_icc_sensitivity(
        true_icc = 0.8, supposed_icc = 0.8,
        n_raters = 4, width = 0.4, G = 2,
        seed = 1
      )),
      documented = "supposed_icc",
      unsupported = c("estimated_icc", "estimated_rho")
    ),
    ss_aipe_mixed_effects_sensitivity = list(
      call = quote(ss_aipe_mixed_effects_sensitivity(
        true_total_var = 1, true_var_X = 1, true_icc = 0.2,
        true_reg_coef = 0.3, supposed_total_var = 1, supposed_var_X = 1,
        supposed_icc = 0.2, cluster_size = 10, width = 0.4, G = 2, seed = 1
      )),
      documented = c(
        "supposed_total_var", "supposed_var_X", "supposed_icc",
        "supposed_icc_X", "true_reg_coef", "mean_reg_coef",
        "median_reg_coef", "sd_reg_coef"
      ),
      unsupported = c(
        "estimated_total_var", "estimated_var_X", "estimated_icc",
        "estimated_icc_X", "true_beta", "mean_beta", "median_beta",
        "sd_beta"
      )
    )
  )
  for (member in names(echoes)) {
    e <- echoes[[member]]
    # The planners' messages and warnings are not the property under
    # test.
    res <- suppressMessages(suppressWarnings(eval(e$call)))
    expect_true(all(e$documented %in% res$term), info = member)
    expect_false(any(e$unsupported %in% res$term), info = member)
    expect_false(any(startsWith(res$term, "estimated_")), info = member)
  }
})
