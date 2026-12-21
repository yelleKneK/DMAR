test_that(
  "the correlated baseline matches Appendix constraints in a multigroup fit",
  {
    d <- lavaan::HolzingerSwineford1939
    sets <- list(visual = paste0("x", 1:3), text = paste0("x", 4:6))
    form <- paste(c(
      "visual =~ a1*x1 + a2*x2 + a3*x3", "text =~ a4*x4 + a5*x5 + a6*x6",
      "visual ~ 0*1", "text ~ 0*1", "visual ~~ text",
      sprintf("x%d ~~ v%d*x%d", 1:6, 1:6, 1:6),
      sprintf("a%d^2 * v1 == a1^2 * v%d", 2:6, 2:6)
    ), collapse = "\n")
    ref <- suppressWarnings(lavaan::cfa(form, d,
      group = "school", std.lv = TRUE,
      group.equal = c(
        "loadings", "intercepts", "residuals", "lv.variances",
        "lv.covariances"
      ),
      meanstructure = TRUE
    ))
    expect_true(lavaan::lavInspect(ref, "converged"))
    a <- invariance_cfi(d, sets, "school")
    b <- attr(a, "baseline")
    expect_equal(b$chisq, unname(lavaan::fitMeasures(ref, "chisq")),
      tolerance = 2e-6
    )
    expect_equal(b$df, unname(lavaan::fitMeasures(ref, "df")))
    expect_equal(unname(b$covariance), unname(as.matrix(lavaan::fitted(ref)[[
      1
    ]]$cov)), tolerance = 2e-5, ignore_attr = TRUE)
    expect_equal(b$means, colMeans(d[unlist(sets)]))
    e <- a$chisq - a$df
    B <- b$chisq - b$df
    d21 <- e[2] - e[1]
    d32 <- e[3] - e[2]
    expect_equal(a$modified_cfi_previous[2], 1 - max(d21, 0)/max(
      B - e[1], d21,
      0
    ))
    expect_equal(a$modified_cfi_current[3], 1 - max(d32, 0)/max(
      B - e[3], d32,
      0
    ))
    expect_true(is.na(a$modified_cfi_previous[1]))
    by_group <- attr(a, "group_chisq")
    expect_equal(unname(tapply(by_group$chisq, factor(by_group$model,
                                 levels = a$model
                               ), sum)), a$chisq, ignore_attr = TRUE)
    expect_true(all(a$chisq < b$chisq))
    d$x1 <- 10*d$x1 + 100
    altered <- invariance_cfi(d, sets, "school")
    expect_equal(a$modified_cfi_previous, altered$modified_cfi_previous,
      tolerance = 1e-5
    )
    expect_equal(b$chisq, attr(altered, "baseline")$chisq, tolerance = 1e-7)
  }
)


test_that(
  "one factor, group sizes, and the returned common-case rows are explicit",
  {
    d <- lavaan::HolzingerSwineford1939
    sets <- list(visual = paste0("x", 1:4))
    d$x1[1] <- NA
    a <- suppressWarnings(invariance_cfi(d, sets, "school"))
    expect_false(1L %in% attr(a, "rows_used"))
    expect_equal(sum(attr(a, "group_sizes")), 300)
    expect_true(is.na(attr(a, "baseline")$phi))
    expect_equal(attr(a, "baseline")$df, 2*(4 + 10) - 9)
    d$school <- "single"
    expect_error(invariance_cfi(d, sets, "school"), "more complete cases|group")
    expect_error(invariance_cfi(d, sets, "x1"), "grouping column")
    d$school <- NA_character_
    expect_error(invariance_cfi(d, sets, "school"), "group")
  }
)
