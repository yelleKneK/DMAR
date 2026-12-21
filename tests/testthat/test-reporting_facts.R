test_that(
  "the permutation p-value keeps the randomization scheme that produced it",
  {
    # Five observations have choose(5, 2) possible assignments.
    exact_fit <- vargha_delaney_A(c(1, 4), c(2, 3, 6),
      test = "permutation",
      exact = TRUE
    )
    set.seed(113)
    random_fit <- vargha_delaney_A(c(1, 4), c(2, 3, 6),
      test = "permutation",
      exact = FALSE, R = 31L
    )
    expect_equal(
      attr(exact_fit, "resampling")[["n_arrangements"]],
      choose(5, 2)
    )
    expect_match(
      paste(capture.output(print(exact_fit)), collapse = " "),
      "all 10"
    )
    expect_match(
      paste(capture.output(print(random_fit)), collapse = " "),
      "31 random"
    )
    expect_identical(
      capture.output(print(unserialize(serialize(random_fit, NULL)))),
      capture.output(print(random_fit))
    )
    for (field in names(attr(random_fit, "resampling"))) {
      for (replacement in list(NULL, if (field == "exact") TRUE else 12L)) {
        edit <- random_fit
        attr(edit, "resampling")[[field]] <- replacement
        for (report in list(
          print, format, as_kable, generics::tidy,
          dmar_metadata
        )) {
          expect_error(report(edit), class = "dmar_result_invalid")
        }
      }
    }
  }
)

test_that(
  "interval, prior and Monte Carlo summaries preserve their fitted origin",
  {
    x <- ss_aipe_partial_r_sensitivity(
      true_cor = 0.4, supposed_cor = 0.4,
      width = 0.4, p = 4L, G = 20L, seed = 113
    )
    original <- dmar_metadata(x)[["simulation"]]
    expect_equal(original[["attempted"]], 20L)
    expect_equal(original[["returned"]] + original[["failed"]], 20L)
    expect_equal(original[["denominator"]], original[["returned"]])
    n_met <- round(original[["width_target_probability"]]*original[[
      "returned"
    ]])
    expect_equal(
      original[["width_target_mc_ci"]],
      stats::binom.test(n_met, original[["returned"]])[["conf.int"]]
    )
    y <- x[rev(seq_len(nrow(x))), ]
    expect_identical(dmar_metadata(y)[["simulation"]], original)
    for (field in names(original)) {
      changed <- x
      attr(changed, "simulation")[[field]] <- original[[field]] + 1
      expect_error(generics::tidy(changed), class = "dmar_result_invalid")
      expect_error(dmar_metadata(changed), class = "dmar_result_invalid")
    }
    attr(y, "interval") <- "fisher_z"
    expect_error(print(y), class = "dmar_result_invalid")

    bayes <- bayes_one_sample_t(mean = 1, sd = 2, N = 12L)
    expect_identical(attr(bayes, "prior_family"), "cauchy")
    expect_no_error(as_kable(bayes))
    attr(bayes, "prior_family") <- "normal"
    expect_error(print(bayes), class = "dmar_result_invalid")
  }
)

test_that(
  base::paste0(
    "verification keeps reporting summaries without copying fitted models ",
    "or draws"
  ),
  {
    make_result <- function() {
      table <- data.frame(term = "omega", estimate = 0.7)
      attr(table, "bootstrap") <- list(
        attempted = 5L, returned = 4L,
        t = cbind(
          "scale:maximal_reliability" =
            c(0.7, 0.6, NA, 0.8, 0.7)
        ),
        statistic = identity,
        jackknife = list(
          attempted = 7L, failed = 1L,
          t = matrix(0.7, 7L)
        )
      )
      attr(table, "imputation") <- list(status = c(
        "proper", "improper",
        "proper"
      ))
      attr(table, "fit") <- new.env()
      .as_dmar_tbl(table, subclass = "dmar_ci_bifactor")
    }
    fit <- make_result()
    facts <- attr(fit, "original_result")[["facts"]]
    expect_null(facts[["fit"]])
    expect_null(facts[["bootstrap"]][["statistic"]])
    expect_null(facts[["bootstrap"]][["t"]])
    expect_null(facts[["bootstrap"]][["jackknife"]][["t"]])
    expect_equal(facts[["bootstrap"]][["maximal_reliability_returned"]], 4)
    expect_null(facts[["imputation"]][["status"]])
    expect_true("status_summary" %in% names(facts[["imputation"]]))
    attr(fit, "bootstrap")[["t"]][1L] <- 0.71
    expect_no_error(dmar_metadata(fit))
    attr(fit, "bootstrap")[["t"]][1L] <- NA_real_
    expect_error(dmar_metadata(fit), class = "dmar_result_invalid")

    fit <- make_result()
    attr(fit, "bootstrap")[["jackknife"]][["failed"]] <- 0L
    expect_error(print(fit), class = "dmar_result_invalid")
    fit <- make_result()
    attr(fit, "imputation")[["status"]][2L] <- "proper"
    expect_error(print(fit), class = "dmar_result_invalid")
  }
)

test_that(
  "factor-specific qualifications survive a plain complete table selection",
  {
    loadings <- rbind(
      item_1 = c(0.9, 0.1), item_2 = c(0.1, 0.8),
      item_3 = c(0.7, 0.2)
    )
    x <- factor_congruence(loadings, loadings)
    ref <- attr(x, "original_result")[["facts"]]
    expect_equal(diag(ref[["congruence_matrix"]]), rep(1, 2L),
      ignore_attr = TRUE
    )
    original <- unserialize(serialize(x, NULL))
    view <- .dmar_record_tidy(x, x)
    plain <- rbind(view, view)
    selected <- plain[rev(seq_len(nrow(x))), , drop = FALSE]
    restored <- .dmar_verified_result(selected)
    expect_identical(attr(restored, "congruence_matrix"), ref[[
      "congruence_matrix"
    ]])
    attr(original, "congruence_matrix")[1L] <- 0.1
    expect_error(as_kable(original), class = "dmar_result_invalid")
  }
)

test_that(
  "glance verifies retention counts and the number of marker corrections",
  {
    mat <- matrix(0.4,
      nrow = 3L, ncol = 3L,
      dimnames = list(letters[1:3], letters[1:3])
    )
    diag(mat) <- 1
    fit <- parallel_analysis(S = mat, N = 100L, G = 200L, seed = 113)
    summary <- generics::glance(fit)
    expect_equal(summary[["usable"]] + summary[["failed"]], 200L)
    attr(fit, "counts")[["failed"]] <- 25L
    expect_error(generics::glance(fit), class = "dmar_result_invalid")

    corrected <- common_method_adjusted_r(mat, N = 100L, marker_r = c(0, 0.1))
    expect_equal(generics::glance(corrected)[["n_markers"]], 2L)
    expect_identical(
      attr(corrected, "original_result")[["facts"]][["adjusted"]],
      c("0", "0.1")
    )
    attr(corrected, "adjusted") <- attr(corrected, "adjusted")[1L]
    expect_error(generics::glance(corrected), class = "dmar_result_invalid")
  }
)
