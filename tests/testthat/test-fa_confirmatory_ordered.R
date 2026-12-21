skip_if_not_installed("lavaan")
skip_on_cran()

ordered_cfa_data <- function() {
  withr::local_seed(113)
  N <- 800L
  eta <- matrix(stats::rnorm(N*2L), N, 2L)
  eta[, 2L] <- 0.5*eta[, 1L] + sqrt(0.75)*eta[, 2L]
  loading <- c(0.65, 0.70, 0.75, 0.80, 0.60, 0.70, 0.75, 0.65)
  response <- eta[, rep(1:2, each = 4L)]*rep(loading, each = N) +
    matrix(stats::rnorm(N*8L), N, 8L)*
      rep(sqrt(1 - loading^2), each = N)
  response[, 2L] <- response[, 2L] + 0.25*response[, 1L]
  data <- as.data.frame(apply(response, 2L, function(x) {
    as.integer(cut(x, c(-Inf, -1.3, -0.8, -0.3, 0.2, 0.7, 1.2, Inf)))
  }))
  names(data) <- paste0("y", seq_len(8L))
  list(data = data, response = response)
}

test_that("ordered CFA estimates thresholds and matches lavaan inference", {
  data <- ordered_cfa_data()$data[, 1:6]
  items <- names(data)
  model <- paste("f =~", paste(items, collapse = " + "))
  reference <- lavaan::cfa(model,
    data = data, ordered = items,
    estimator = "WLSMV", std.lv = TRUE
  )
  fit <- cfa_k(
    data = data, factors = list(f = items), ordered = items,
    estimator = "WLSMV", missing = "listwise", output = "fit"
  )
  pt <- lavaan::parTable(fit)
  threshold <- pt$op == "|"
  expect_equal(sum(threshold), 36L)
  expect_true(all(pt$free[threshold] > 0L))
  expect_true(all(pt$se[threshold] > 0))
  measures <- c(
    "df", "chisq", "chisq.scaled", "cfi.robust", "tli.robust",
    "rmsea.robust", "srmr"
  )
  expect_equal(.sem_lavaan_measures(fit, measures),
    lavaan::fitMeasures(reference, measures),
    tolerance = 1e-5
  )
  expect_equal(unname(lavaan::fitMeasures(fit, "df")), 9)
  ss <- lavaan::standardizedSolution(fit)
  ref <- lavaan::standardizedSolution(reference)
  compare <- c("est.std", "se", "ci.lower", "ci.upper")
  expect_equal(ss[ss$op == "=~", compare],
    ref[ref$op == "=~", compare],
    tolerance = 1e-5,
    ignore_attr = TRUE
  )
  expect_equal(pt$est[threshold],
    lavaan::parTable(reference)$est[
      lavaan::parTable(reference)$op == "|"
    ],
    tolerance = 1e-5
  )
  expect_equal(pt$se[threshold],
    lavaan::parTable(reference)$se[
      lavaan::parTable(reference)$op == "|"
    ],
    tolerance = 1e-5
  )

  measurement <- suppressMessages(fa_confirmatory(
    data = data, factors = list(f = items), ordered = TRUE,
    estimator = "WLSMV", missing = "listwise", output = "measurement"
  ))
  loading <- ref$est.std[ref$op == "=~"]
  variance <- 1 - loading^2
  V <- lavaan::vcov(reference)[seq_along(items), seq_along(items)]
  ave_gradient <- 2*loading/length(items)
  information_sum <- sum((loading^2)/variance)
  H_gradient <- (2*loading/(variance^2))/((1 + information_sum)^2)
  expected <- c(
    ave_f = mean(loading^2),
    H_f = information_sum/(1 + information_sum)
  )
  expected_se <- c(
    ave_f = sqrt(drop(crossprod(ave_gradient, V %*% ave_gradient))),
    H_f = sqrt(drop(crossprod(H_gradient, V %*% H_gradient)))
  )
  rows <- match(names(expected), measurement$term)
  expect_equal(measurement$estimate[rows], unname(expected), tolerance = 1e-5)
  expect_equal(measurement$se[rows], unname(expected_se), tolerance = 1e-5)
})

test_that(
  "ordered two-factor wrappers preserve correlations and equality models",
  {
    data <- ordered_cfa_data()$data
    items <- names(data)
    model <- paste(
      "f1 =~", paste(items[1:4], collapse = " + "),
      "\nf2 =~", paste(items[5:8], collapse = " + ")
    )
    reference <- lavaan::cfa(model,
      data = data, ordered = items,
      estimator = "WLSMV", std.lv = TRUE
    )
    fit <- cfa_2(
      data = data, factor_1 = items[1:4], factor_2 = items[5:8],
      ordered = TRUE, estimator = "WLSMV", missing = "listwise",
      output = "fit"
    )
    measures <- c(
      "df", "chisq.scaled", "cfi.robust", "tli.robust",
      "rmsea.robust"
    )
    expect_equal(.sem_lavaan_measures(fit, measures),
      lavaan::fitMeasures(reference, measures),
      tolerance = 1e-5
    )
    expect_equal(lavaan::lavInspect(fit, "cor.lv"),
      lavaan::lavInspect(reference, "cor.lv"),
      tolerance = 1e-5
    )
    for (flag in list(c(TRUE, FALSE), c(FALSE, TRUE), c(TRUE, TRUE))) {
      constrained <- fa_confirmatory(
        data = data,
        factors = list(f1 = items[1:4], f2 = items[5:8]), ordered = TRUE,
        estimator = "WLSMV", missing = "listwise", equal_loading = flag[1L],
        equal_error = flag[2L], output = "fit"
      )
      equal_model <- paste0(
        "f1 =~ a*y1 + a*y2 + a*y3 + a*y4\n",
        "f2 =~ b*y5 + b*y6 + b*y7 + b*y8"
      )
      equal_reference <- lavaan::cfa(equal_model,
        data = data, ordered = items,
        estimator = "WLSMV", std.lv = TRUE
      )
      expect_equal(.sem_lavaan_measures(constrained, measures),
        lavaan::fitMeasures(equal_reference, measures),
        tolerance = 1e-5
      )
      expect_true(all(lavaan::parTable(constrained)$free[
        lavaan::parTable(constrained)$op == "|"
      ] > 0L))
    }
  }
)

test_that("mixed CFA normalizes only the ordered latent responses", {
  generated <- ordered_cfa_data()
  data <- generated$data
  data[, 5:8] <- generated$response[, 5:8] + 2
  items <- names(data)
  model <- paste(
    "f1 =~", paste(items[1:4], collapse = " + "),
    "\nf2 =~", paste(items[5:8], collapse = " + ")
  )
  reference <- lavaan::cfa(model,
    data = data, ordered = items[1:4],
    estimator = "WLSMV", std.lv = TRUE
  )
  fit <- fa_confirmatory(
    data = data,
    factors = list(f1 = items[1:4], f2 = items[5:8]), ordered = items[1:4],
    estimator = "WLSMV", missing = "listwise", output = "fit"
  )
  expect_equal(lavaan::fitMeasures(fit, c("chisq", "chisq.scaled", "df")),
    lavaan::fitMeasures(reference, c("chisq", "chisq.scaled", "df")),
    tolerance = 1e-5
  )
  ss <- lavaan::standardizedSolution(fit)
  ref <- lavaan::standardizedSolution(reference)
  expect_equal(ss$est.std[ss$op == "=~"], ref$est.std[ref$op == "=~"],
    tolerance = 1e-5
  )
})

test_that("ordered equal errors allow a loading in the reverse direction", {
  data <- ordered_cfa_data()$data[, 1:4]
  data$y4 <- 8L - data$y4
  fit <- fa_confirmatory(
    data = data, factors = list(f = names(data)),
    ordered = TRUE, estimator = "WLSMV", missing = "listwise",
    equal_error = TRUE, output = "fit"
  )
  reference <- lavaan::cfa(
    "f =~ a*y1 + a*y2 + a*y3 + b*y4\na + b == 0",
    data = data, ordered = TRUE, estimator = "WLSMV", std.lv = TRUE
  )
  measures <- c(
    "df", "chisq", "chisq.scaled", "cfi.robust", "tli.robust",
    "rmsea.robust"
  )
  expect_equal(.sem_lavaan_measures(fit, measures),
    lavaan::fitMeasures(reference, measures),
    tolerance = 1e-5
  )
  # lavaan warns about the shared labels in defined parameters; only the
  # individual loading rows are compared here.
  ss <- suppressWarnings(lavaan::standardizedSolution(fit))
  ref <- lavaan::standardizedSolution(reference)
  expect_equal(ss$est.std[ss$op == "=~"], ref$est.std[ref$op == "=~"],
    tolerance = 1e-5
  )
})

test_that("ordered-factor columns follow the categorical CFA path", {
  data <- ordered_cfa_data()$data
  items <- names(data)
  ordered_data <- as.data.frame(lapply(data, ordered))
  factors <- list(f1 = items[1:4], f2 = items[5:8])
  explicit <- fa_confirmatory(
    data = data, factors = factors, ordered = TRUE,
    estimator = "WLSMV", missing = "listwise", output = "fit"
  )
  inferred <- expect_native_note(fa_confirmatory(
    data = ordered_data,
    factors = factors, output = "fit"
  ), "WLSMV")
  union_data <- ordered_data
  union_data[, 5:8] <- data[, 5:8]
  combined <- expect_native_note(fa_confirmatory(
    data = union_data,
    factors = factors, ordered = items[5:8], output = "fit"
  ), "WLSMV")
  for (fit in list(inferred, combined)) {
    expect_equal(lavaan::coef(fit), lavaan::coef(explicit), tolerance = 1e-5)
    expect_equal(.sem_lavaan_measures(fit), .sem_lavaan_measures(explicit),
      tolerance = 1e-5
    )
  }
  expect_error(fa_confirmatory(
    data = ordered_data, factors = factors,
    ordered = FALSE
  ), "must be TRUE", class = "dmar_argument_invalid")
  expect_error(cfa_1(data = ordered_data, items = items[1:4]),
    "ordered categorical",
    class = "dmar_argument_invalid"
  )
  expect_error(cfa_1(data = data, items = items[1:4], ord = TRUE),
    "ordered categorical",
    class = "dmar_argument_invalid"
  )
  expect_error(fa_bifactor(data = ordered_data, factors = factors),
    "fits continuous items",
    class = "dmar_argument_invalid"
  )
  expect_error(
    fa_second_order(
      data = ordered_data, factors = factors,
      second_order = list(g = c("f1", "f2"))
    ),
    "fits continuous items",
    class = "dmar_argument_invalid"
  )

  continuous <- as.data.frame(ordered_cfa_data()$response[, 1:4])
  names(continuous) <- items[1:4]
  continuous$unused <- ordered(data$y5)
  fit <- cfa_1(data = continuous, items = items[1:4], output = "fit")
  expect_equal(length(lavaan::lavNames(fit, "ov.ord")), 0L)
})

test_that("ordered robust indices do not depend on how scales are fixed", {
  data <- ordered_cfa_data()$data
  items <- names(data)
  factors <- list(f1 = items[1:4], f2 = items[5:8])
  model <- paste(
    "f1 =~", paste(items[1:4], collapse = " + "),
    "\nf2 =~", paste(items[5:8], collapse = " + ")
  )
  reference <- lavaan::cfa(model,
    data = data, ordered = items, estimator = "WLSMV", std.lv = TRUE
  )
  measures <- c(
    "cfi.robust", "tli.robust", "nnfi.robust", "rni.robust", "rmsea.robust",
    "rmsea.ci.lower.robust", "rmsea.ci.upper.robust", "rmsea.pvalue.robust",
    "rmsea.notclose.pvalue.robust"
  )
  # lavaan fixes the latent responses' variances in this fit, and its robust
  # indices are formed from them in every version.
  theirs <- unclass(lavaan::fitMeasures(reference, measures))
  ours <- .sem_robust_ordered(reference, .sem_free_delta(reference))
  expect_named(ours, measures, ignore.order = TRUE)
  expect_equal(ours[measures], theirs, tolerance = 1e-6, ignore_attr = TRUE)
  # The same model with the items' residual variances estimated.
  fit <- fa_confirmatory(data,
    factors = factors, ordered = TRUE, estimator = "WLSMV",
    missing = "listwise", output = "fit"
  )
  expect_equal(.sem_robust_ordered(fit, .sem_free_delta(fit))[measures],
    theirs,
    tolerance = 1e-5, ignore_attr = TRUE
  )
  table <- fa_confirmatory(data,
    factors = factors, ordered = TRUE, estimator = "WLSMV",
    missing = "listwise", rmsea_conf_level = 0.95
  )
  at95 <- lavaan::fitMeasures(reference, measures,
    fm.args = list(rmsea.ci.level = 0.95)
  )
  rows <- c("cfi", "tli", "nnfi", "rmsea", "rmsea_ci_lower", "rmsea_ci_upper")
  expect_equal(table$estimate[match(rows, table$term)],
    unname(unclass(at95)[measures[c(1:3, 5:7)]]),
    tolerance = 1e-5
  )
  wide <- sem_fit_measures(fit, conf_level = 0.95)
  expect_equal(
    wide$value[match(c("cfi", "rmsea", "rmsea_ci_upper"), wide$term)],
    unname(unclass(at95)[measures[c(1L, 5L, 7L)]]),
    tolerance = 1e-5
  )
  # Two groups.
  data$g <- rep(c("a", "b"), c(500L, 300L))
  by_group <- lavaan::cfa(model,
    data = data, ordered = items, estimator = "WLSMV", std.lv = TRUE,
    group = "g"
  )
  expect_equal(
    .sem_robust_ordered(by_group, .sem_free_delta(by_group))[measures],
    unclass(lavaan::fitMeasures(by_group, measures)),
    tolerance = 1e-6, ignore_attr = TRUE
  )
  # They rest on the correlations alone, so a fit that restricts the
  # thresholds has none.
  equal <- lavaan::cfa(model,
    data = data, ordered = items, estimator = "WLSMV", std.lv = TRUE,
    group = "g", group.equal = "thresholds"
  )
  expect_true(.sem_thresholds_restricted(.sem_free_delta(equal)))
  expect_false(.sem_thresholds_restricted(.sem_free_delta(by_group)))
  expect_length(.sem_robust_ordered(equal, .sem_free_delta(equal)), 0L)
  expect_no_warning(fm <- .sem_lavaan_measures(equal))
  expect_true(all(is.na(fm[endsWith(names(fm), ".robust")])))
  expect_true(is.finite(fm[["cfi.scaled"]]))
  expect_warning(none <- sem_fit_measures(equal),
    "The robust RMSEA and CFI are not available for this fit",
    fixed = TRUE
  )
  expect_true(is.na(none$value[none$term == "cfi"]))
})
