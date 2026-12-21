test_that(
  "new native results inherit their original methods after serialization",
  {
    skip_if_not_installed("lavaan")
    one <- mlmr(mpg ~ wt + hp, data = mtcars, ci_method = "wald")
    many <- mlmr_mv(cbind(mpg, disp) ~ wt + hp,
      data = mtcars,
      ci_method = "wald", effect_sizes = FALSE
    )
    invisible(capture.output(corr <- correlations_test(mtcars[c(
      "mpg", "wt",
      "hp"
    )])))
    scores <- orthogonal_polynomial(4L)
    objects <- list(one, many, summary(one), summary(many), corr, scores)
    expected <- list(
      c("dmar_mlmr", "mlmr"),
      c("dmar_mlmr_mv", "mlmr_mv"),
      c("dmar_summary_mlmr", "summary.mlmr"),
      c("dmar_summary_mlmr_mv", "summary.mlmr_mv"),
      c("dmar_correlations_test", "correlations_test"),
      c(
        "dmar_orthogonal_polynomial", "orthogonal_polynomial", "matrix",
        "array"
      )
    )
    for (i in seq_along(objects)) {
      original <- objects[[i]]
      reopened <- unserialize(serialize(original, NULL))
      expect_identical(class(original), expected[[i]])
      expect_identical(class(reopened), expected[[i]])
      expect_true(inherits(reopened, expected[[i]][[2L]]))
      older <- reopened
      class(older) <- expected[[i]][-1L]
      expect_identical(capture.output(print(reopened)), capture.output(print(
        older
      )))
      if (i <= 2L) {
        for (accessor in list(
          stats::coef, stats::vcov, stats::nobs,
          stats::fitted, stats::residuals, stats::formula,
          stats::confint, generics::glance,
          function(x) generics::tidy(x, conf_int = TRUE)
        )) {
          expect_identical(accessor(reopened), accessor(older))
        }
        expect_identical(
          capture.output(print(summary(reopened))),
          capture.output(print(summary(older)))
        )
      }
    }
  }
)
