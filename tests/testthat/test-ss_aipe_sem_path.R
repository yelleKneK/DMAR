test_that(
  "ss_aipe_sem_path plans the expected sample size for a labeled path",
  {
    skip_on_cran()
    skip_if_not_installed("lavaan")

    pop_model <- "
    f1 =~ 1*y1 + 0.8*y2 + 0.8*y3
    f2 =~ 1*y4 + 0.8*y5 + 0.8*y6
    f2 ~ 0.5*f1
    f1 ~~ 1*f1
    f2 ~~ 0.75*f2
    y1 ~~ 0.5*y1; y2 ~~ 0.5*y2; y3 ~~ 0.5*y3
    y4 ~~ 0.5*y4; y5 ~~ 0.5*y5; y6 ~~ 0.5*y6
  "
    Sigma <- cov_sem(pop_model)$sigma_theta

    analysis_model <- "
    f1 =~ y1 + y2 + y3
    f2 =~ y4 + y5 + y6
    f2 ~ b*f1
  "

    out <- ss_aipe_sem_path(
      model = analysis_model, true_cov_matrix = Sigma,
      width = 0.30, which_path = "b"
    )

    expect_s3_class(out, "dmar_tbl")

    necessary_N <- out$value[out$term == "necessary_N"]
    expect_equal(necessary_N, 264)
    # Fit the population model anew at each candidate size and read the
    # reported Wald interval for the labeled path directly from lavaan.
    path_width <- function(n) {
      fit <- lavaan::sem(analysis_model, sample.cov = Sigma, sample.nobs = n)
      pars <- lavaan::parameterEstimates(fit, level = 0.95)
      path <- pars[pars[["label"]] == "b", ]
      expect_equal(nrow(path), 1L)
      path[["ci.upper"]] - path[["ci.lower"]]
    }
    expect_lte(path_width(necessary_N), 0.30)
    expect_gt(path_width(necessary_N - 1L), 0.30)

    plan <- function(...) {
      ss_aipe_sem_path(analysis_model, Sigma, 0.30, "b", ...)
    }
    expect_no_message(quiet <- plan(verbose = FALSE))
    expect_identical(quiet, out)
    # The diagnostics and internal-result switches keep their original slots.
    invisible(capture.output(
      positional <- capture_messages(by_position <- plan(
        0.95, NULL,
        TRUE, FALSE
      ))
    ))
    invisible(capture.output(
      diagnostic <- capture_messages(by_name <- plan(verbose = TRUE))
    ))
    expect_identical(by_position, out)
    expect_identical(by_name, out)
    expect_true(any(grepl("Parameters:.*b", diagnostic)))
    expect_true(any(grepl("Observed variables:.*y1.*y6", diagnostic)))
    expect_identical(positional, diagnostic)
    err <- expect_error(plan(detail = TRUE), class = "dmar_argument_spelling")
    expect_identical(err[["arg"]], "detail")
    expect_match(conditionMessage(err), "verbose", fixed = TRUE)
    expect_error(ss_aipe_sem_path_sensitivity(detail = TRUE),
      class = "dmar_argument_spelling"
    )
    expect_error(plan(verbose = NA), class = "dmar_argument_invalid")

    path_index <- out$value[out$term == "path_index"]
    expect_true(path_index > 0)
    expect_equal(path_index, round(path_index))

    var_theta_j <- out$value[out$term == "var_theta_j"]
    expect_true(is.finite(var_theta_j))
    expect_true(var_theta_j > 0)
  }
)

test_that(
  "ss_aipe_sem_path errors when which_path is not a labeled parameter",
  {
    skip_on_cran()
    skip_if_not_installed("lavaan")

    pop_model <- "
    f1 =~ 1*y1 + 0.8*y2 + 0.8*y3
    f2 =~ 1*y4 + 0.8*y5 + 0.8*y6
    f2 ~ 0.5*f1
    f1 ~~ 1*f1
    f2 ~~ 0.75*f2
    y1 ~~ 0.5*y1; y2 ~~ 0.5*y2; y3 ~~ 0.5*y3
    y4 ~~ 0.5*y4; y5 ~~ 0.5*y5; y6 ~~ 0.5*y6
  "
    Sigma <- cov_sem(pop_model)$sigma_theta

    analysis_model <- "
    f1 =~ y1 + y2 + y3
    f2 =~ y4 + y5 + y6
    f2 ~ b*f1
  "

    expect_error(
      ss_aipe_sem_path(
        model = analysis_model, true_cov_matrix = Sigma,
        width = 0.30, which_path = "not_a_label"
      ),
      "not a labeled parameter"
    )
  }
)

test_that(
  base::paste0(
    "ss_aipe_sem_path() reads the sample size an assurance adjusts from ",
    "the fit that takes '...'"
  ),
  {
    skip_on_cran()
    skip_if_not_installed("lavaan")

    # With std.lv = TRUE the path is estimated with each factor's disturbance
    # variance at one, 0.5 / sqrt(0.75) here, and its sampling variance and
    # so the plan change with it. The assurance adjustment rises with the
    # sample size it adjusts, which is read from that same fit.
    pop_model <- "
    f1 =~ 1*y1 + 0.8*y2 + 0.8*y3
    f2 =~ 1*y4 + 0.8*y5 + 0.8*y6
    f2 ~ 0.5*f1
    f1 ~~ 1*f1
    f2 ~~ 0.75*f2
    y1 ~~ 0.5*y1; y2 ~~ 0.5*y2; y3 ~~ 0.5*y3
    y4 ~~ 0.5*y4; y5 ~~ 0.5*y5; y6 ~~ 0.5*y6
  "
    Sigma <- cov_sem(pop_model)$sigma_theta
    analysis_model <- "
    f1 =~ y1 + y2 + y3
    f2 =~ y4 + y5 + y6
    f2 ~ b*f1
  "
    plan <- function(...) {
      out <- ss_aipe_sem_path(
        model = analysis_model, true_cov_matrix = Sigma,
        width = 0.30, which_path = "b", ...
      )
      out[["value"]][out[["term"]] == "necessary_N"]
    }
    n_marker <- plan()
    n_std <- plan(std.lv = TRUE)
    expect_gt(n_std, n_marker)
    expect_gt(plan(assurance = 0.9, std.lv = TRUE), plan(assurance = 0.9))
  }
)

test_that("unit-variance exogenous factors target a correlation", {
  skip_if_not_installed("lavaan")
  loading <- c(0.72, 0.76, 0.66, 0.70, 0.81, 0.64)
  block <- rep(1:2, each = 3)
  cross <- ifelse(outer(block, block, "=="), 1, 0.4)
  sigma <- outer(loading, loading)*cross
  diag(sigma) <- 1
  dimnames(sigma) <- rep(list(paste0("y", 1:6)), 2)
  model <- "f1 =~ y1+y2+y3; f2 =~ y4+y5+y6; f1 ~~ rho*f2"
  plan <- ss_aipe_sem_path(model, sigma, 0.25, "rho", std.lv = TRUE)
  # Direct expected information for six loadings, six variances and rho.
  expect_equal(plan$value[plan$term == "necessary_N"], 324)
})
