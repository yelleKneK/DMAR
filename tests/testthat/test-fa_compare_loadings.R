test_that(
  "paired loading comparisons keep common cases and oriented loadings",
  {
    skip_if_not_installed("lavaan")
    data <- lavaan::HolzingerSwineford1939
    data$x2 <- -data$x2
    data$x6[1:10] <- NA_real_
    data$unused <- NA_real_
    blocks <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6))
    result <- fa_compare_loadings(data, blocks)
    correct <- lavaan::cfa("visual =~ x1+x2+x3\ntextual =~ x4+x5+x6",
      data = data[-(1:10), ], std.lv = TRUE, se = "none"
    )
    lambda <- lavaan::standardizedSolution(correct, se = FALSE)
    expect_equal(result$loadings$loading_joint,
      lambda$est.std[lambda$op == "=~"],
      tolerance = 1e-6
    )
    expect_equal(result$rows_used, 11:nrow(data))
    expect_equal(result$model_fit$df, c(0, 0, 8))
    expect_equal(
      result$loadings$difference,
      result$loadings$loading_joint - result$loadings$loading_alone
    )
    expect_output(print(result), "Just-identified")
    expect_s4_class(result$fits$joint, "lavaan")
    expect_error(fa_compare_loadings(data, blocks[1]), class = "dmar_refusal")
    expect_error(fa_compare_loadings(data, blocks, "percentile", B = 1),
      class = "dmar_count_invalid"
    )
    stop_at_two <- function(done, total) done != 2L
    e <- tryCatch(fa_compare_loadings(data, blocks, "percentile",
                    B = 400L,
                    seed = 17, progress = stop_at_two
                  ), error = identity)
    expect_s3_class(e, "dmar_bootstrap_cancelled")
    expect_identical(e$done, 2L)
    expect_identical(e$total, 400L)
  }
)

test_that("named CFA wrappers retain the caller's factor labels", {
  skip_if_not_installed("lavaan")
  x <- lavaan::HolzingerSwineford1939
  f1 <- cfa_1(x, paste0("x", 1:3), factor_name = "visual", output = "fit")
  f2 <- cfa_2(x, paste0("x", 1:3), paste0("x", 4:6),
    factor_names = c("visual", "textual"), output = "fit"
  )
  expect_identical(lavaan::lavNames(f1, "lv"), "visual")
  expect_identical(lavaan::lavNames(f2, "lv"), c("visual", "textual"))
  expect_error(cfa_1(x, factor_name = NA_character_), class = "dmar_refusal")
  expect_error(cfa_2(x, 1:3, 4:6, factor_names = c("a", "a")),
    class = "dmar_refusal"
  )
})

test_that(
  "standalone and joint reliability and discrimination use the common cases",
  {
    skip_if_not_installed("lavaan")
    d <- lavaan::HolzingerSwineford1939
    d$x1 <- -d$x1
    d$x4[1:13] <- NA_real_
    blocks <- list(
      visual = paste0("x", 1:3), textual = paste0("x", 4:6),
      speed = paste0("x", 7:9)
    )
    out <- fa_compare_loadings(d, blocks)
    used <- d[out$rows_used, ]
    for (m in c("alone", "joint")) {
      for (key in names(blocks)) {
        fit <- if (m == "joint") out$fits$joint else out$fits$alone[[key]]
        # The observed-fit lavaan syntax defines these three quantities
        # explicitly; the bootstrap uses a simpler fit with no := parameters.
        p <- lavaan::parameterEstimates(fit)
        terms <- c("omega", "ave", "H")
        expected <- p$est[match(paste0(terms, "_", key), p$lhs)]
        z <- subset(out$coefficients, model == m & factor == key)
        expect_identical(z$term, terms)
        expect_equal(z$estimate, expected, tolerance = 1e-9)
        expect_true(all(is.na(z$ci_lower) & is.na(z$ci_upper)))
      }
    }
    z <- out$discriminant
    expect_equal(z$htmt, htmt(used, blocks)$htmt)
    expect_equal(z$shared_variance, z$correlation^2)
    ave <- subset(out$coefficients, model == "joint" & term == "ave")
    expect_equal(z$ave_1, ave$estimate[match(z$factor_1, ave$factor)])
    expect_equal(z$ave_2, ave$estimate[match(z$factor_2, ave$factor)])
    expect_equal(z$ave_1_exceeds_shared, z$ave_1 > z$shared_variance)
    expect_equal(z$ave_2_exceeds_shared, z$ave_2 > z$shared_variance)
    expect_true(all(z$correlation[z$factor_1 == "visual"] < 0))
    expect_identical(out$model_fit$just_identified, c(TRUE, TRUE, TRUE, FALSE))
  }
)

test_that(
  "coefficient and correlation intervals use the same paired case draws",
  {
    skip_if_not_installed("lavaan")
    local_small_B()
    d <- lavaan::HolzingerSwineford1939
    blocks <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6))
    b <- 8L
    result <- fa_compare_loadings(d, blocks,
      ci_method = "percentile",
      B = b, seed = 113L, conf_level = 0.8
    )
    expect_equal(result$bootstrap$usable, b)
    withr::local_seed(113L)
    rows <- replicate(b, sample.int(nrow(d), replace = TRUE), simplify = FALSE)
    data_from_fit <- function(x) {
      c(
        x$coefficients$estimate, x$discriminant$correlation,
        x$loadings$loading_alone, x$loadings$loading_joint
      )
    }
    # Refit the original-data entry point on every directly drawn sample.
    points <- vapply(rows, function(i) {
      data_from_fit(fa_compare_loadings(d[i, ], blocks))
    }, data_from_fit(result))
    expect_limits <- function(p, observed) {
      expected <- apply(points, 1L, stats::quantile, probs = p, names = FALSE)
      expect_equal(observed, expected, tolerance = 1e-6)
    }
    for (limit in c("lower", "upper")) {
      col <- paste0("ci_", limit)
      observed <- c(
        result$coefficients[[col]], result$discriminant[[col]],
        result$loadings[[paste0("loading_alone_", col)]],
        result$loadings[[paste0("loading_joint_", col)]]
      )
      expect_limits(if (limit == "lower") 0.1 else 0.9, observed)
    }
  }
)

test_that(
  "optional EFA and signed cut tests compare the stated model restrictions",
  {
    skip_if_not_installed("lavaan")
    data <- lavaan::HolzingerSwineford1939
    groups <- list(
      visual = paste0("x", 1:3), textual = paste0("x", 4:6),
      speed = paste0("x", 7:9)
    )
    result <- fa_compare_loadings(data, groups,
      compare_efa = TRUE,
      correlation_cut = 0.75
    )
    rows <- result$restriction_tests
    # ML EFA likelihood from lavaan::efa; three interior cut statistics
    # from the authors' semTools::discriminantValidity implementation.
    expect_equal(rows$chisq, c(62.40879, 29.53508, 13.24118, 67.88311),
      tolerance = 1e-6
    )
    expect_identical(rows$df, c(12L, 1L, 1L, 1L))
    expect_equal(rows$p_value, stats::pchisq(rows$chisq, rows$df,
      lower.tail = FALSE
    ))
    expect_true(all(rows$status == "ok"))
    data$x1 <- -data$x1
    reverse <- fa_compare_loadings(data, groups,
      correlation_cut =
        0.75
    )$restriction_tests
    expect_equal(reverse$chisq, rows$chisq[-1], tolerance = 1e-6)
    expect_true(all(reverse$correlation[1:2] < 0))
    small <- fa_compare_loadings(data, groups,
      correlation_cut =
        0.35
    )$restriction_tests
    expect_equal(small$status[1:2], rep("at_or_above_cut", 2))
    expect_equal(small$chisq[1:2], c(0, 0))
    expect_equal(small$p_value[1:2], c(1, 1))
    boundary <- fa_compare_loadings(data, groups,
      correlation_cut = 1
    )$restriction_tests
    expect_true(all(is.na(boundary$p_value)))
    expect_true(all(boundary$status == "singular_multifactor_null"))
    two <- fa_compare_loadings(data, groups[1:2L], correlation_cut = 1)
    merged <- lavaan::cfa("merged =~ x1+x2+x3+x4+x5+x6", data = data)
    direct <- -2*as.numeric(lavaan::fitMeasures(merged, "logl") -
                              lavaan::fitMeasures(two$fits$joint, "logl"))
    expect_equal(two$restriction_tests$chisq, direct, tolerance = 1e-6)
    expect_null(fa_compare_loadings(data, groups[1:2L])$restriction_tests)
    expect_error(fa_compare_loadings(data, groups, correlation_cut = 0),
      class = "dmar_refusal"
    )
    expect_error(fa_compare_loadings(data, groups, compare_efa = 1),
      class = "dmar_refusal"
    )
  }
)
