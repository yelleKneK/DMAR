test_that(
  "noncentral intervals record levels, tails and actual probabilities",
  {
    constructors <- list(
      function(...) ci_nc_t(3, 20, ...),
      function(...) ci_nc_F(7, df_1 = 5, df_2 = 40, ...),
      function(...) ci_nc_chisq(20, df = 5, ...)
    )
    cdfs <- list(
      function(ncp) stats::pt(3, 20, ncp),
      function(ncp) stats::pf(7, 5, 40, ncp),
      function(ncp) stats::pchisq(20, 5, ncp)
    )
    for (i in seq_along(constructors)) {
      result <- constructors[[i]](
                                  conf_level = NULL, alpha_lower = 0.01,
                                  alpha_upper = 0.04)
      expect_s3_class(result, "dmar_tbl")
      expect_identical(result$conf_level, c(0.95, 0.95))
      expect_identical(dmar_metadata(result)$tail_areas, c(
        lower = 0.01,
        upper = 0.04
      ))
      expect_equal(vapply(result$value, cdfs[[i]], numeric(1L)),
        c(0.99, 0.04),
        tolerance = 1e-7
      )
      expect_equal(result$prob_less, c(0.99, 0.04), tolerance = 1e-7)
      expect_match(
        paste(capture.output(print(result)), collapse = " "),
        "unequal tail areas"
      )
      td <- generics::tidy(result)
      expect_identical(td$term, c("ci_lower", "ci_upper"))
      expect_identical(td$value, result$value)
      expect_identical(attr(td, "tail_areas", exact = TRUE), c(
        lower = 0.01,
        upper = 0.04
      ))
      g <- generics::glance(unserialize(serialize(result[2:1, ], NULL)))
      expect_identical(g$ci_lower, result$value[1L])
      expect_identical(g$ci_upper, result$value[2L])
      expect_identical(g$alpha_lower, 0.01)
      expect_identical(g$alpha_upper, 0.04)
      expect_false("estimate" %in% c(names(td), names(g)))
      expect_error(results_sentence(result))
      expect_error(results_sentence(g))
      expect_error(generics::tidy(result[1L, ]), class = "dmar_result_invalid")
      result$prob_less[1L] <- 0
      expect_error(print(result), class = "dmar_result_invalid")
    }
  }
)

test_that("a finite level below one and a truly tiny tail remain distinct", {
  endpoints <- data.frame(
    term = c("ci_lower", "ci_upper"), value = c(0, 30),
    prob_less = c(1, 1e-20), prob_greater = c(0, 1)
  )
  x <- DMAR:::.nc_limits_result(endpoints, NULL, 0, 1e-20,
    distribution = "F", statistic = 7, df = c(5, 40)
  )
  expect_identical(x$conf_level, rep(NA_real_, 2))
  expect_identical(x$alpha_upper, rep(1e-20, 2))
  expect_identical(generics::glance(x)$alpha_upper, 1e-20)
  expect_identical(dmar_metadata(x)$tail_areas, c(lower = 0, upper = 1e-20))
  shown <- paste(capture.output(print(x)), collapse = "\n")
  expect_match(shown, "upper tail area")
  expect_false(grepl("100%", shown, fixed = TRUE))
  expect_equal(as.numeric(format(x)$prob_less[2L]), 1e-20, tolerance = 0)
  y <- DMAR:::.nc_limits_result(endpoints, NULL, 0, .Machine$double.eps/2,
    distribution = "F", statistic = 7, df = c(5, 40)
  )
  expect_lt(y$conf_level[1L], 1)
  footer <- paste(capture.output(print(y)), collapse = "\n")
  expect_false(grepl("100%", footer, fixed = TRUE))
  expect_match(footer, "one-sided")
})

test_that(
  "covariance comparisons preserve failures and successful likelihoods",
  {
    skip_if_not_installed("nlme")
    d <- data.frame(
      subject = rep(seq_len(8L), each = 3L),
      time = rep(c(1, 1, 2), 8), y = sin(seq_len(24L))
    )
    supplied <- c("IND", "UN")
    x <- compare_cov_structures(d, "y", "subject", "time",
      structures = supplied
    )
    expect_s3_class(x, "dmar_tbl")
    expect_identical(x$structure, supplied)
    expect_true(is.na(x$fit_error[1L]))
    diagnostic <- x$fit_error[2L]
    expect_true(is.character(diagnostic) && !is.na(diagnostic) && nzchar(
      diagnostic
    ))
    expect_true(any(grepl(diagnostic, dmar_metadata(x)$footer, fixed = TRUE)))
    expect_true(all(is.na(x$LRT_vs_UN_p)))
    d$time <- factor(d$time)
    reference <- nlme::gls(y ~ time, data = d, method = "ML")
    expect_equal(x$log_lik[1L], as.numeric(stats::logLik(reference)))
    expect_equal(x$AIC[1L], stats::AIC(reference))
    expect_identical(generics::glance(x)$n_failed, 1L)
    expect_identical(generics::tidy(x)$fit_error[2L], diagnostic)
    x$fit_error[2L] <- "reason changed"
    expect_error(print(x), class = "dmar_result_invalid")
  }
)

test_that(
  "generalized eta squared retains its scientific result on each path",
  {
    fit <- stats::aov(breaks ~ wool*tension, data = datasets::warpbreaks)
    x <- eta_squared_generalized(fit, observed = "wool")
    a <- stats::anova(fit)
    ss <- a[["Sum Sq"]]
    expect_equal(x$eta_squared_generalized[2L], ss[2L]/sum(ss))
    expect_identical(x$effect, rownames(a)[1:3])
    expect_s3_class(x, "dmar_tbl")
    d <- data.frame(
      id = factor(rep(seq_len(6L), each = 3L)),
      visit = factor(rep(seq_len(3L), 6L)),
      y = rep(seq_len(3L), 6L) + sin(seq_len(18L))
    )
    multi <- stats::aov(y ~ visit + Error(id/visit), data = d)
    strata <- eta_squared_generalized(multi)
    expect_s3_class(strata, "dmar_tbl")
    expect_identical(strata$effect, "visit")
    expect_true("stratum" %in% names(strata))
    means <- tapply(d$y, d$visit, mean)
    expect_equal(
      strata$eta_squared_generalized,
      unname(6*sum((means - mean(d$y))^2)/sum((d$y - mean(d$y))^2))
    )
    from_ss <- eta_squared_generalized(
      SS_effect = 3, SS_observed = 2,
      SS_error = 5
    )
    expect_equal(from_ss$eta_squared_generalized, 0.3)
    from_F <- eta_squared_generalized(
      F_effect = 3, df_effect = 1, F_observed = 2,
      df_observed = 1, df_error = 5
    )
    expect_identical(
      from_F$eta_squared_generalized,
      from_ss$eta_squared_generalized
    )
    expect_identical(generics::tidy(x)$estimate, x$eta_squared_generalized)
    none <- ci_eta_squared_generalized(
      object = fit, observed = "wool",
      ci_method = "none"
    )
    expect_identical(none$eta_squared_generalized, x$eta_squared_generalized)
    expect_false(identical(none$result_id, x$result_id))
    expect_error(
      eta_squared_generalized(stats::lm(
        breaks ~ 1,
        datasets::warpbreaks
      )),
      class = "dmar_argument_invalid"
    )
  }
)
