test_that("paired selection replays direct fits and restores the RNG", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939
  models <- c(free = "x1 ~~ x2", zero = "x1 ~~ 0*x2")
  fits <- lapply(models, lavaan::sem, data = d)
  set.seed(143)
  state <- .Random.seed
  x <- sem_selection_stability(fits, "BIC", B = 6, seed = 76)
  expect_identical(.Random.seed, state)
  set.seed(76)
  rows <- replicate(6, sample.int(nrow(d), replace = TRUE), simplify = FALSE)
  for (k in seq_along(models)) {
    direct <- vapply(rows, function(i) {
      as.numeric(stats::BIC(lavaan::sem(models[k], data = d[i, ])))
    }, numeric(1))
    expect_equal(x$draws$value[x$draws$model == names(models)[k]], direct,
                 tolerance = 1e-8)
  }
  expect_equal(sum(x$selection$share), 1)
  expect_equal(unname(x$counts[1:3]), c(6, 6, 0))
  ties <- sem_selection_stability(list(a = fits$free, b = fits$free),
                                  "AIC", B = 4, seed = 11)
  expect_equal(unname(ties$counts), c(4, 4, 0, 4))
  expect_equal(ties$selection$tied_best, c(4, 4))
  expect_equal(ties$selection$share, c(0.5, 0.5))
})

test_that("failed candidate fits exclude the whole paired attempt", {
  skip_if_not_installed("lavaan")
  d <- data.frame(x = c(1, rep(0, 11)), y = seq_len(12))
  f <- lavaan::sem("x ~~ y", data = d)
  g <- lavaan::sem("x ~~ 0*y", data = d)
  invisible(capture.output(
    out <- sem_selection_stability(list(f = f, g = g), B = 12, seed = 106)
  ))
  expect_gt(out$counts[["failed"]], 0)
  expect_gt(out$counts[["usable"]], 0)
  bad <- unique(out$draws$attempt[out$draws$status != "ok"])
  expect_equal(length(bad), unname(out$counts["failed"]))
  expect_true(all(is.na(out$draws$credit[out$draws$attempt %in% bad])))
  expect_equal(sum(out$selection$share), 1)
  s <- lavaan::sem("x ~~ y", sample.cov = stats::cov(d), sample.nobs = nrow(d))
  expect_error(sem_selection_stability(list(f = s, g = s)), "raw observations")
})

test_that("group-stratified and FIML draws preserve the analysis design", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939
  d$x1[c(7, 12, 83)] <- NA_real_
  m <- "x1 ~~ x2"
  fit <- lavaan::sem(m, data = d, group = "school", missing = "ml")
  out <- sem_selection_stability(list(a = fit, b = fit), B = 2, seed = 97)
  groups <- lavaan::lavInspect(fit, "case.idx")
  set.seed(97)
  indices <- replicate(2, unlist(lapply(groups, function(i) {
    i[sample.int(length(i), replace = TRUE)]
  }), use.names = FALSE), simplify = FALSE)
  direct <- vapply(indices, function(i) {
    as.numeric(stats::BIC(lavaan::sem(m, data = d[i, ], group = "school",
                                      missing = "ml")))
  }, numeric(1))
  expect_equal(out$draws$value[out$draws$model == "a"], direct,
               tolerance = 1e-7)
  expect_equal(unname(out$counts["usable"]), 2)
})
