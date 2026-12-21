test_that("a reordered fit keeps its interval and mixed fits are refused", {
  small <- ci_smd(smd = 0.50, n_1 = 5L, n_2 = 5L)
  large <- ci_smd(smd = 0.55, n_1 = 200L, n_2 = 200L)
  re <- small[order(small[["value"]], decreasing = TRUE), ]
  expect_identical(generics::tidy(re), generics::tidy(small))
  expect_identical(results_sentence(re), results_sentence(small))
  expect_identical(
    results_sentence(unserialize(serialize(re, NULL))),
    results_sentence(small)
  )
  expect_identical(class(rbind(small, small)), "data.frame")
  reporters <- list(
    generics::tidy, results_sentence,
    function(x) capture.output(print(x))
  )
  for (fn in reporters) {
    for (field in c("value", "conf_level", "term")) {
      changed <- small
      if (field == "value") changed[[field]][1L] <- -0.3
      if (field == "conf_level") changed[[field]] <- 0.6
      if (field == "term") changed[[field]][1L] <- "other"
      expect_error(fn(changed), class = "dmar_result_invalid")
    }
    for (i in list(c(1L, 2L), c(1L, 1L, 3L), integer())) {
      expect_error(fn(small[i, ]), class = "dmar_result_invalid")
    }
  }
  left <- small[small[["term"]] == "smd", ]
  right <- large[large[["term"]] != "smd", ]
  for (args in list(list(left, right), list(right, left))) {
    plain <- do.call(rbind, args)
    expect_identical(class(plain), "data.frame")
    expect_error(results_sentence(plain), class = "dmar_result_invalid")
  }
})

test_that(
  "a row-binding operation cannot combine a different fit's endpoints",
  {
    skip_if_not_installed("dplyr")
    a <- ci_smd(smd = 0.5, n_1 = 5L, n_2 = 5L)
    b <- ci_smd(smd = 0.55, n_1 = 200L, n_2 = 200L)
    est <- a[a[["term"]] == "smd", ]
    bounds <- b[b[["term"]] != "smd", ]
    for (mixed in list(dplyr::bind_rows(est, bounds), dplyr::bind_rows(
      bounds,
      est
    ))) {
      for (i in list(seq_len(nrow(mixed)), order(mixed[["value"]]))) {
        x <- mixed[i, ]
        expect_error(generics::tidy(x), class = "dmar_result_invalid")
        expect_error(results_sentence(x), class = "dmar_result_invalid")
        expect_error(print(x), class = "dmar_result_invalid")
      }
    }
  }
)

test_that(
  "complete intervals stack with rbind() or as plain copies, not bind_rows()",
  {
    skip_if_not_installed("dplyr")
    fit <- function(m, ...) {
      ci_c(
        means = c(m, 1), s_anova = 1, c_weights = c(1, -1),
        n_per_group = c(9L, 9L), ...
      )
    }
    a <- generics::tidy(fit(2))
    b <- generics::tidy(fit(3))
    u <- generics::tidy(fit(3, alpha_lower = 0.01, alpha_upper = 0.04))
    stacked <- rbind(a, b)
    expect_identical(class(stacked), "data.frame")
    expect_no_error(capture.output(print(stacked)))
    for (id in unique(stacked[["result_id"]])) {
      one <- stacked[stacked[["result_id"]] == id, ]
      expect_type(results_sentence(one), "character")
    }
    plain <- dplyr::bind_rows(as.data.frame(a), as.data.frame(u))
    expect_identical(class(plain), "data.frame")
    expect_no_error(capture.output(print(plain)))
    expect_identical(plain[["estimate"]], c(a[["estimate"]], u[["estimate"]]))
    expect_true(all(is.na(plain[["alpha_lower"]][seq_len(nrow(a))])))
    expect_equal(plain[["alpha_lower"]][-seq_len(nrow(a))], rep(0.01, nrow(u)))
    for (stack in list(
      dplyr::bind_rows(a, b),
      dplyr::bind_rows(list(first = a, second = b), .id = "comparison"),
      dplyr::bind_rows(a, u),
      dplyr::bind_rows(fit(2), fit(3))
    )) {
      expect_error(print(stack), "rbind", class = "dmar_result_invalid")
      expect_error(results_sentence(stack), class = "dmar_result_invalid")
    }
  }
)

test_that("wide fitted output detects changed endpoints and methods", {
  raw <- data.frame(
    term = "contrast", estimate = 1.2, ci_lower = 0.5,
    ci_upper = 2.2, ci_method = "wald", conf_level = 0.9
  )
  fit <- .as_dmar_tbl(raw, conf_level = 0.9)
  for (field in c("ci_lower", "ci_method")) {
    changed <- fit
    changed[[field]] <- if (field == "ci_lower") 0.6 else "bootstrap"
    expect_error(results_sentence(changed), class = "dmar_result_invalid")
    expect_error(generics::tidy(changed), class = "dmar_result_invalid")
    expect_error(print(changed), class = "dmar_result_invalid")
  }
  display <- as.data.frame(fit)
  display[["ci_lower"]] <- 0.6
  expect_identical(class(display), "data.frame")
  expect_equal(fit[["ci_lower"]], 0.5)
})

test_that(
  "the Fieller gap survives row order and has the score-test membership",
  {
    v1 <- 0.3201
    v2 <- 0.4009
    cov <- 0.2848
    fit <- ci_ratio_of_means_paired(
      mean_1 = 0.75, mean_2 = 2.33, sd_1 = sqrt(10*v1), sd_2 = sqrt(10*v2),
      r = cov/sqrt(v1*v2), N = 10L, conf_level = 0.995
    )
    x <- fit[rev(seq_len(nrow(fit))), ]
    row <- generics::tidy(x)
    expect_identical(row[["term"]], "ratio")
    expect_identical(row, generics::tidy(fit))
    expect_identical(results_sentence(x), results_sentence(fit))
    gap <- c(row[["excluded_lower"]], row[["excluded_upper"]])
    expect_true(all(is.finite(gap)))
    q <- stats::qt((1 - 0.995)/2, df = 9, lower.tail = FALSE)
    probes <- c(
      -1, gap[1L] - 0.001, gap[1L] + 0.001, mean(gap),
      gap[2L] - 0.001, gap[2L] + 0.001, 200
    )
    accepted <- abs(0.75 - probes*2.33) <=
      q*sqrt(v1 - 2*cov*probes + v2*(probes^2))
    expect_identical(probes <= gap[1L] | probes >= gap[2L], accepted)
    lost <- fit[!startsWith(fit[["term"]], "excluded_"), ]
    expect_error(results_sentence(lost), class = "dmar_result_invalid")
    expect_error(generics::tidy(lost), class = "dmar_result_invalid")
    expect_error(print(lost), class = "dmar_result_invalid")
  }
)


test_that(
  base::paste0(
    "row selection preserves matrix-valued measurements, including ",
    "repeated labels"
  ),
  {
    for (terms in list(c("a", "b"), c("a", "a"))) {
      x <- data.frame(
        term = terms, estimate = c(0.4, 0.5),
        ci_lower = c(0.1, 0.2), ci_upper = c(0.7, 0.8)
      )
      x$replicates <- I(matrix(c(1, 4, 3, 2), nrow = 2L))
      fit <- .as_dmar_tbl(x, conf_level = 0.95)
      row <- subset(fit, estimate == 0.5)
      expect_identical(
        results_sentence(row),
        paste0(terms[2L], " = 0.50, 95% CI [0.20, 0.80]")
      )
      row$replicates[1L, 2L] <- 7
      expect_error(results_sentence(row), class = "dmar_result_invalid")
    }
  }
)

test_that(
  base::paste0(
    "restacked tidy data report complete original intervals and refuse ",
    "combinations"
  ),
  {
    a <- generics::tidy(ci_proportion(12L, 40L, conf_level = 0.90))
    b <- generics::tidy(ci_proportion(30L, 60L, conf_level = 0.99))
    stack <- rbind(a, b)
    expect_identical(class(stack), "data.frame")
    expect_setequal(names(attributes(stack)), c("names", "row.names", "class"))
    expect_type(stack$result_id, "character")
    stack <- unserialize(serialize(stack, NULL))
    for (source in list(a, b)) {
      id <- source$result_id[1L]
      view <- subset(stack, result_id == id)
      expect_identical(results_sentence(view), results_sentence(source))
      expect_identical(
        results_sentence(view[rev(seq_len(nrow(view))), ]),
        results_sentence(source)
      )
    }
    wrong <- rbind(a[a$term == "proportion", ], b[b$term != "proportion", ])
    expect_error(results_sentence(wrong), class = "dmar_result_invalid")
    expect_true(
                any(grepl(
                  "proportion", capture.output(print(stack)),
                  fixed = TRUE
                )))
    expect_identical(class(wrong), "data.frame")
    expect_no_error(capture.output(print(wrong)))
    stripped <- stack
    stripped$result_id <- as.character(stripped$result_id)
    expect_error(
      results_sentence(stripped[stripped$result_id ==
                                  a$result_id[1], ]),
      class = "dmar_result_invalid"
    )
    forged <- subset(stack, result_id == a$result_id[1])
    forged$estimate[forged$term == "proportion"] <- 0.99
    expect_error(results_sentence(forged), class = "dmar_result_invalid")
    edited <- a
    edited$estimate[edited$term == "proportion"] <- 0.99
    expect_error(print(edited), class = "dmar_result_invalid")
    expect_error(format(edited), class = "dmar_result_invalid")
    expect_identical(format(a), format.data.frame(a))
    display <- as.data.frame(a)
    expect_identical(class(display), "data.frame")
    expect_null(attr(display, "original_result"))
    expect_null(attr(as.data.frame(stack), "original_results"))
    if (requireNamespace("dplyr", quietly = TRUE)) {
      selected <- dplyr::filter(stack, result_id == b$result_id[1L])
      expect_identical(results_sentence(selected), results_sentence(b))
      mixed <- dplyr::bind_rows(
        a[a$term == "proportion", ],
        b[b$term != "proportion", ]
      )
      expect_error(results_sentence(mixed), class = "dmar_result_invalid")
    }
  }
)

test_that(
  base::paste0(
    "the reports refuse rows without a recorded origin, and as.data.frame() ",
    "extracts them as a plain data frame"
  ),
  {
    fit <- ci_smd(smd = 0.5, n_1 = 30L, n_2 = 30L)
    old <- fit[c("term", "value")]
    attr(old, "original_result") <- NULL
    for (report in list(results_sentence, generics::tidy, print)) {
      expect_error(report(old), class = "dmar_result_invalid")
    }
    display <- as.data.frame(old)
    expect_identical(class(display), "data.frame")
    expect_identical(display$value, fit$value)
    display$value[1L] <- 99
    expect_false(identical(display$value, fit$value))
  }
)


test_that(
  "named interval rows from plain tables cannot combine unidentified fits",
  {
    first <- sem_fit_measures(chisq = 85.3, df = 24, N = 301, p = 9)
    other <- sem_fit_measures(chisq = 86.9, df = 24, N = 301, p = 9)
    a <- as.data.frame(first)[first$term == "rmsea", c("term", "value")]
    b <- as.data.frame(other)[
      other$term %in% c("rmsea_ci_lower", "rmsea_ci_upper"),
      c("term", "value")
    ]
    mixed <- rbind(a, b)
    expect_error(results_sentence(mixed, term = "rmsea", conf_level = 0.95),
      class = "dmar_result_invalid"
    )
  }
)


test_that(
  "a malformed identifier or fitted record is an explicit reporting refusal",
  {
    fit <- ci_smd(smd = 0.5, n_1 = 30L, n_2 = 30L)
    bad <- fit
    bad$result_id <- 1L
    expect_error(results_sentence(bad), class = "dmar_result_invalid")
    attr(fit, "original_result") <- 4
    expect_error(results_sentence(fit), class = "dmar_result_invalid")
  }
)


test_that(
  base::paste0(
    "scientific qualifications survive storage and refuse changes before ",
    "reporting"
  ),
  {
    x <- data.frame(term = c("ci_lower", "smd", "ci_upper"), value = c(
      0.2, 0.4,
      0.6
    ))
    attr(x, "analysis_notes") <- c("Robust indices could not be computed.")
    attr(x, "fit_columns") <- c(
      fit_columns = "Conventional fit indices are shown."
    )
    attr(x, "h1_diagnostic") <- "Unrestricted H1 diagnostics are unavailable."
    attr(x, "method") <- list(estimator = "ML", criterion = "BIC")
    attr(x, "residual_cor") <- list(
      largest = 0.32, items = c("y1", "y2"),
      saturated = FALSE
    )
    attr(x, "two_stage") <- list(rows = list(read = 100L, nobs = 90L))
    attr(x, "bootstrap") <- list(
      attempted = 800L, returned = 690L,
      failed = 110L, bootstrap_status = "qualified"
    )
    fit <- .as_dmar_tbl(x, conf_level = 0.95)
    reopened <- unserialize(serialize(fit, NULL))
    expect_identical(dmar_metadata(reopened), dmar_metadata(fit))
    for (name in c(
      "analysis_notes", "fit_columns", "h1_diagnostic", "two_stage",
      "bootstrap"
    )) {
      changed <- fit
      attr(changed, name) <- NULL
      for (report in list(
        dmar_metadata, generics::tidy, results_sentence, format,
        print
      )) {
        expect_error(report(changed), class = "dmar_result_invalid")
      }
    }
    fit_method <- fit
    attr(fit_method, "method")$criterion <- "AIC"
    expect_error(print(fit_method), class = "dmar_result_invalid")
    attr(reopened, "residual_cor")$largest <- 0.001
    expect_error(dmar_metadata(reopened), class = "dmar_result_invalid")
    reopened <- fit
    attr(reopened, "bootstrap")$returned <- 800L
    expect_error(dmar_metadata(reopened), class = "dmar_result_invalid")
    changed <- fit
    attr(changed, "fit_columns")[1L] <- "Robust indices are shown."
    expect_error(print(changed), class = "dmar_result_invalid")
  }
)


test_that(
  "added p-values and edited derived confidence sets cannot change a report",
  {
    values <- data.frame(
      term = "mean", estimate = 0.5, ci_lower = 0.2,
      ci_upper = 0.8
    )
    fit <- .as_dmar_tbl(values, conf_level = 0.95)
    expect_identical(results_sentence(fit), "mean = 0.50, 95% CI [0.20, 0.80]")
    fit$p_value <- 0.00001
    expect_error(results_sentence(fit), class = "dmar_result_invalid")
    expect_error(format(fit), class = "dmar_result_invalid")
    fit <- nnt_from_smd(
      smd = 0.3, smd_ci_lower = -0.1, smd_ci_upper = 0.7,
      conf_level = 0.9
    )
    rows <- generics::tidy(fit)
    rows$excluded_lower[rows$term == "nnt"] <- 999
    expect_error(results_sentence(rows, term = "nnt"),
      class = "dmar_result_invalid"
    )
  }
)
