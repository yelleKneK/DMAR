test_that("a supplied replication count requires a bootstrap method", {
  x <- data.frame(a = c(1, 3, 2, 4), b = c(1, 2, 4, 3), c = c(2, 1, 3, 4))
  design <- list(
    list(
      average_variance_extracted, list(loadings = c(0.6, 0.7)),
      "percentile"
    ),
    list(ci_ratio_of_means, list(x = x$a, y = x$b), "percentile"),
    list(ci_ratio_of_means_paired, list(x = x$a, y = x$b), "percentile"),
    list(cohen_kappa, list(rater_1 = x$a, rater_2 = x$b), "bca"),
    list(fleiss_kappa, list(ratings = as.matrix(x)), "bca"),
    list(fraction_missing_information, list(fit = NULL), "percentile"),
    list(R2_mixed_effects, list(model = NULL), '"boot"'),
    list(reliability, list(data = x, type = "alpha"), "percentile"),
    list(reliability_alpha, list(data = x), "percentile"),
    list(reliability_omega, list(data = x), "percentile"),
    list(reliability_H, list(loadings = c(0.6, 0.7)), "percentile"),
    list(reliability_kr20, list(data = x > 2), "percentile"),
    list(reliability_omega_categorical, list(data = x), "percentile"),
    list(ss_aipe_reliability_sensitivity, list(
      true_reliability = 0.8,
      specified_N = 100, n_items = 3, width = 0.1
    ), "percentile"),
    list(mlmr, list(formula = a ~ b, data = x, ci_method = "wald"), '"boot"'),
    list(mlmr_mv, list(formula = cbind(a, b) ~ c, data = x), '"boot"')
  )
  for (case in design) {
    e <- expect_error(do.call(case[[1L]], c(case[[2L]], list(B = 10000L))),
      class = "dmar_argument_invalid"
    )
    expect_identical(e[["arg"]], "B")
    expect_match(conditionMessage(e), case[[3L]], fixed = TRUE)
  }
})

test_that(
  "requesting a bootstrap runs the requested count and preserves the estimate",
  {
    x <- c(9, 13, 10, 8, 11, 15, 12, 10)
    y <- c(7, 12, 8, 6, 13, 14, 10, 7)
    for (fun in list(ci_ratio_of_means, ci_ratio_of_means_paired)) {
      analytic <- fun(x, y)
      boot <- fun(x, y, ci_method = "percentile", B = 400L, seed = 113L)
      estimate <- function(out) out[["value"]][match("ratio", out[["term"]])]
      expect_equal(estimate(analytic), mean(x)/mean(y), tolerance = 1e-13)
      expect_identical(estimate(analytic), estimate(boot))
      expect_equal(attr(boot, "B"), 400L)
      limits <- boot[["value"]][match(
        c("ci_lower", "ci_upper"),
        boot[["term"]]
      )]
      expect_true(all(is.finite(limits)))
      expect_lt(limits[1L], estimate(boot))
      expect_gt(limits[2L], estimate(boot))
    }
    args <- list(
      true_reliability = 0.8, specified_N = 80, n_items = 4L,
      width = 0.3, G = 2L, seed = 113L, progress = FALSE
    )
    analytic <- do.call(ss_aipe_reliability_sensitivity, args)
    boot <- do.call(
      ss_aipe_reliability_sensitivity,
      c(args, list(ci_method = "percentile", B = 400L))
    )
    expect_s3_class(analytic, "dmar_tbl")
    expect_equal(attr(boot, "B"), 400L)
  }
)

test_that(
  "NULL replication defaults pass through wrappers and complete-item handling",
  {
    x <- holzinger_swineford[, c(
      "t6_paragraph_comprehension", "t7_sentence",
      "t9_word_meaning"
    )]
    dispatched <- reliability(x, type = "alpha", B = NULL)
    direct <- reliability_alpha(x)
    expect_equal(dispatched[["value"]], direct[["value"]])
    ordinal <- as.data.frame(lapply(x, function(z) {
      as.integer(cut(z, stats::quantile(z, c(0, 1/3, 2/3, 1)),
        include.lowest = TRUE
      ))
    }))
    pairwise <- reliability_omega_categorical(ordinal,
      missing = "pairwise",
      B = NULL
    )
    complete <- reliability_omega_categorical(ordinal, missing = "listwise")
    expect_equal(pairwise[["value"]], complete[["value"]])
    expect_null(attr(pairwise, "B"))
    e <- expect_error(mlmr_mv(
      cbind(t6_paragraph_comprehension, t7_sentence) ~
        t9_word_meaning,
      data = x,
      point_estimates_only = TRUE, ci_method = "boot",
      B = 400L
    ), class = "dmar_argument_invalid")
    expect_identical(e[["arg"]], "B")
  }
)
