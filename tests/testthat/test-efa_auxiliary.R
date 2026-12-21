test_that("auxiliary EFA fits the joint likelihood and its information", {
  skip_if_not_installed("lavaan")
  items <- paste0("x", 1:6)
  aux <- c("ageyr", "agemo")
  data <- lavaan::HolzingerSwineford1939[c(items, aux)]
  data[1:8, items] <- NA
  data$x2[11:45] <- NA
  measurement <- paste0('efa("efa")*f', 1:2, " =~ ", paste(items,
    collapse = " + "
  ))
  explicit <- c(
    measurement,
    "ageyr ~~ ageyr + agemo + x1 + x2 + x3 + x4 + x5 + x6",
    "agemo ~~ agemo + x1 + x2 + x3 + x4 + x5 + x6",
    "ageyr ~ 1", "agemo ~ 1"
  )
  for (est in c("ML", "MLR")) {
    result <- suppressMessages(suppressWarnings(fa_exploratory(
      data,
      nfactors = 2, rotation = "none", aux = aux, estimator = est
    )))
    oracle <- lavaan::sem(explicit,
      data = data, estimator = est,
      fixed.x = FALSE,
      cmd = "efa", rotation = "none", bounds = "none", missing = "ml"
    )
    native <- suppressMessages(suppressWarnings(lavaan::sem(
      measurement, data = data, aux = aux, estimator = est, cmd = "efa",
      rotation = "none", bounds = "none", missing = "ml"
    )))
    fit <- attr(result, "fit")
    expect_equal(as.numeric(lavaan::logLik(fit)), as.numeric(lavaan::logLik(
      native
    )))
    expect_equal(
      lavaan::lavInspect(fit, "implied")$cov[items, items],
      lavaan::lavInspect(native, "implied")$cov[items, items]
    )
    expect_equal(attr(result, "method")$N, nrow(data))
    ref <- lavaan::standardizedSolution(oracle)
    actual <- result[result$op == "=~" & result$metric == "standardized", ]
    ref <- ref[ref$op == "=~", ]
    expect_equal(actual$estimate, ref$est.std)
    expect_equal(actual$se, ref$se)
    expect_false(any(result$lhs %in% aux | result$rhs %in% aux))
    expect_equal(
      as.data.frame(attr(result, "fit_measures")),
      as.data.frame(suppressWarnings(sem_fit_measures(native)))
    )
  }
  raw <- suppressMessages(suppressWarnings(fa_exploratory(
    data,
    nfactors = 2, aux = aux, rotation = "oblimin", seed = 72
  )))
  expect_identical(rownames(attr(raw, "rotation_matrices")$pattern), items)
  expect_true(all(is.finite(raw$se[raw$op == "=~"])))
  expect_true(all(is.finite(attr(raw, "factor_quality")$determinacy)))
  expect_error(fa_exploratory(data, aux = aux, items = c(items, aux[1])),
    class = "dmar_argument_invalid"
  )
  expect_error(fa_exploratory(data, aux = aux, missing = "listwise"),
    class = "dmar_argument_invalid"
  )
  expect_error(fa_exploratory(data, aux = aux, estimator = "ULS"),
    class = "dmar_argument_invalid"
  )
})

test_that(
  "auxiliary retention uses the joint covariance and the item reference N",
  {
    skip_if_not_installed("lavaan")
    local_small_B()
    items <- paste0("x", 1:6)
    data <- lavaan::HolzingerSwineford1939[c(items, "ageyr")]
    data[1:4, items] <- NA
    data$x1[11:30] <- NA
    ref_N <- sum(stats::complete.cases(data[items]))
    S <- cov_fiml(data, aux = "ageyr")$S
    standalone <- suppressWarnings(parallel_analysis(data,
      aux = "ageyr",
      G = 20, percentile = 0.75, seed = 42
    ))
    from_S <- suppressWarnings(parallel_analysis(
      S = S, N = ref_N,
      G = 20, percentile = 0.75, seed = 42
    ))
    expect_equal(standalone$estimate, from_S$estimate)
    expect_equal(attr(standalone, "reference_draws"), attr(
      from_S,
      "reference_draws"
    ))
    expect_equal(attr(standalone, "method")$n_joint, nrow(data))
    expect_equal(attr(standalone, "method")$N, ref_N)
    counts <- suppressMessages(suppressWarnings(factor_count(
      data, aux = "ageyr", max_factors = 2, G = 20, percentile = 0.75, seed = 42
    )))
    expect_equal(attr(counts, "method")$N, nrow(data))
    expect_equal(attr(counts, "parallel_analysis")$estimate, from_S$estimate)
    expect_equal(counts$eigenvalue, from_S$estimate[1:2])
  }
)
