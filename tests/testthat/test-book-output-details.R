test_that("book and app quantities are available on their analysis scales", {
  expect_equal(attr(ci_r(0.36, 23), "se_fisher_z"), 1 / sqrt(20))
  fit <- ci_c(
    means = c(12, 9), c_weights = c(1, -1), s_anova = 3,
    n_per_group = c(13, 17), alpha_lower = 0.01, alpha_upper = 0.09
  )
  expect_equal(attr(fit, "se"), 3 * sqrt(1 / 13 + 1 / 17))
  expect_equal(attr(fit, "df_error"), 28)
  expect_equal(unname(attr(fit, "critical_t")), qt(c(0.01, 0.91), 28))
  for (f in c(1.2, 11.221)) {
    snr <- suppressWarnings(ci_snr(f, 4, 50, 55))
    srsnr <- suppressWarnings(ci_srsnr(
      F_value = f, df_1 = 4, df_2 = 50, N = 55
    ))
    expect_equal(attr(snr, "estimate"), 4 * f / 55)
    expect_equal(attr(srsnr, "estimate")^2, 4 * f / 55)
    expect_equal(snr$value, srsnr$value^2)
  }
})

test_that("fixed F intervals distinguish inversion, boundary and empty sets", {
  for (f in c(11.221, 1, 0.001)) {
    fit <- suppressWarnings(ci_pvaf(F_value = f, df_1 = 4, df_2 = 50, N = 55))
    reg <- suppressWarnings(ci_R2(
      F_value = f, df_1 = 4, df_2 = 50, random_predictors = FALSE
    ))
    diag <- attr(fit, "endpoint_diagnostics")
    root <- match(f, c(11.221, 1, 0.001))
    expect_equal(diag$status, c(
      c("inverted", "clamped", "clamped")[root],
      c("inverted", "inverted", "unavailable")[root]
    ))
    expect_equal(attr(reg, "endpoint_diagnostics"), diag)
    if (f <= 1) {
      expect_equal(
        diag$evaluated_probability[1], pf(f, 4, 50, lower.tail = FALSE)
      )
    }
    expect_equal(fit$value[2], 4 * f / (4 * f + 50))
    let <- suppressWarnings(ci_pvaf(
      F_value = f, df_1 = 4, df_2 = 50, N = 55,
      estimate_method = "noncentral_plugin"
    ))
    expect_equal(let$value[2], 4 * f / (4 * f + 55))
    expect_equal(let$value[-2], fit$value[-2])
  }
  open <- ci_pvaf(
    11.221, 4, 50, 55, conf_level = NULL, alpha_lower = 0, alpha_upper = 0.05
  )
  expect_equal(attr(open, "endpoint_diagnostics")$status, c("open", "inverted"))
})

test_that(
  "precomputed and control-standardized intervals retain the analysis scale",
  {
    skip_if_not_installed("ggplot2")
    supplied <- ci_smd_c(smd_c = 0.75, n_C = 12, n_E = 31, conf_level = 0.90)
    a <- plot_smd(interval = supplied)
    b <- plot_smd(smd_c = 0.75, n_1 = 31, n_2 = 12, conf_level = 0.90)
    c <- plot_smd(
      smd_c = smd_c(mean_T = 0.75, mean_C = 0, s_C = 1, n_C = 12),
      interval = supplied$value[c(1, 3)], conf_level = 0.90
    )
    extract <- function(p) {
      rows <- ggplot2::ggplot_build(p)$data
      rows[[which(vapply(rows, function(z) {
        all(c("x", "xend", "y", "yend") %in% names(z)) && nrow(z) == 1 &&
          z$x != z$xend
      }, TRUE))[1]]][c("x", "xend")]
    }
    expect_equal(unname(unlist(extract(a))), supplied$value[c(1, 3)])
    expect_identical(extract(a), extract(b))
    expect_identical(extract(a), extract(c))
    expect_match(a$labels$caption, "control-group SD")
    expect_error(
      plot_smd(interval = supplied, conf_level = 0.99),
      class = "dmar_argument_invalid"
    )
    expect_error(
      plot_smd(smd = 0.1, interval = c(2, -1)), class = "dmar_argument_invalid"
    )
  }
)

test_that("noncentral t density agrees with independent normal mixing", {
  xs <- c(-2, 1, 9, 42, 101)
  ns <- c(-2, 0, 5, 40, 100)
  df <- 17
  ref <- mapply(function(x, n) {
    integrate(function(v) {
      dnorm(x * sqrt(v / df) - n) * sqrt(v / df) * dchisq(v, df)
    }, 0, Inf, rel.tol = 1e-11)$value
  }, xs, ns)
  expect_equal(density_nc_t(xs, df, ns), ref, tolerance = 1e-8)
  expect_equal(density_nc_t(c(-Inf, Inf, NA), 4), c(0, 0, NA))
  expect_equal(density_nc_t(1:5, Inf, 3), dnorm(1:5, 3))
  expect_error(density_nc_t(1:4, 3, c(0, 1)), class = "dmar_argument_invalid")
})

test_that(
  "F and chi-square boundary warnings share specific, compatible classes",
  {
    warnings <- function(expr) {
      out <- list()
      withCallingHandlers(expr, warning = function(w) {
        out[[length(out) + 1L]] <<- w
        invokeRestart("muffleWarning")
      })
      out
    }
    for (result in list(warnings(ci_nc_F(0.001, df_1 = 4, df_2 = 50)),
                        warnings(ci_nc_chisq(0.001, df = 4)))) {
      expect_s3_class(result[[1]], "dmar_nc_lower_boundary")
      expect_s3_class(result[[2]], "dmar_nc_upper_unavailable")
    }
    expect_s3_class(warnings(ci_pvaf(1, 4, 50, 55))[[1]], "dmar_nc_F_clamp")
    expect_s3_class(
      warnings(ci_pvaf(1, 4, 50, 55))[[1]], "dmar_nc_lower_boundary"
    )
  }
)

test_that("n means n_per_group only where no other formal begins with n", {
  withr::local_options(list(warnPartialMatchArgs = FALSE))
  args <- list(means = c(12, 9), s_anova = 3, c_weights = c(1, -1))
  expect_identical(
    do.call(ci_c, c(args, list(n = c(13, 17))))$value,
    do.call(ci_c, c(args, list(n_per_group = c(13, 17))))$value
  )
  expect_error(do.call(ci_sc, c(args, list(n = c(13, 17)))),
               "matches multiple formal")
  expect_no_error(do.call(ci_sc, c(args, list(n_per_group = c(13, 17)))))
  args <- list(ms_between = 10, ms_within = 5, df_between = 4, df_within = 20)
  expect_identical(
    do.call(variance_components_mls, c(args, list(n = 5)))$value,
    do.call(variance_components_mls, c(args, list(n_per_group = 5)))$value
  )
})
