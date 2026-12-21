test_that("midrank concordance agrees with the tie-corrected Friedman test", {
  x <- cbind(c(1, 1, 3, 4, 5), c(2, 2, 4, 5, 3), c(2, 3, 1, 5, 4))
  fit <- kendall_w(x)
  ref <- stats::friedman.test(t(x))
  expect_equal(fit$value[match(
    c("kendall_w", "chi_square", "df", "p_value"),
    fit$term
  )], unname(c(
    ref$statistic/12, ref$statistic, ref$parameter,
    ref$p.value
  )))
  df <- as.data.frame(x)
  df[[1]] <- ordered(df[[1]])
  df[6, ] <- NA
  with_missing <- kendall_w(df)
  expect_equal(
    with_missing$value[with_missing$term == "kendall_w"],
    fit$value[fit$term == "kendall_w"]
  )
  expect_equal(with_missing$value[match(
    c("n_input", "n_targets", "n_raters"),
    with_missing$term
  )], c(6, 5, 3))
  for (directions in list(cbind(1:4, 1:4), cbind(1:4, 4:1))) {
    W <- kendall_w(directions)
    expect_equal(
      W$value[W$term == "kendall_w"],
      as.numeric(identical(directions[, 1], directions[, 2]))
    )
  }
})

test_that("Kendall intervals resample targets and track unusable samples", {
  x <- cbind(c(1, 1, 3, 4, 5), c(2, 2, 4, 5, 3), c(2, 3, 1, 5, 4))
  withr::local_seed(539)
  idx <- replicate(400, sample.int(5, replace = TRUE))
  w <- apply(idx, 2, function(i) {
    suppressWarnings(as.numeric(stats::friedman.test(t(x[i, ]))$statistic)/12)
  })
  before <- .Random.seed
  fit <- suppressWarnings(kendall_w(x,
    ci_method = "percentile", B = 400,
    seed = 539
  ))
  expect_identical(.Random.seed, before)
  expected <- stats::quantile(w, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  expect_equal(fit$value[match(c("ci_lower", "ci_upper"), fit$term)], expected)
  expect_equal(attr(fit, "B_used"), sum(is.finite(w)))
  expect_equal(attr(fit, "n_dropped"), sum(!is.finite(w)))
})

test_that("permutation inference preserves ties and uses the upper tail", {
  x <- cbind(1:3, 1:3)
  withr::local_seed(428)
  R <- 499
  # For two identical strict rankings, only the identity matches W = 1.
  identity <- replicate(R, identical(sample.int(3), 1:3))
  before <- .Random.seed
  fit <- kendall_w(x, test_method = "permutation", R = R, seed = 428)
  expect_identical(.Random.seed, before)
  expect_equal(fit$value[fit$term == "p_value"], (sum(identity) + 1)/(R + 1))
  expect_equal(attr(fit, "test_method"), "permutation")
  expect_error(kendall_w(x, R = 5), class = "dmar_argument_invalid")
  expect_error(kendall_w(x, B = 5), class = "dmar_argument_invalid")
  expect_error(kendall_w(matrix(1, 4, 2)), class = "dmar_argument_invalid")
  expect_error(
    kendall_w(matrix(1:4, ncol = 1)), class = "dmar_argument_invalid"
  )
  expect_error(kendall_w(data.frame(score = 1:3, labels = letters[1:3])),
    class = "dmar_argument_invalid"
  )
})


test_that("seeded resampling is repeatable and counts unusable draws", {
  x <- cbind(1:5, c(2, 1, 4, 5, 3), c(4, 2, 1, 3, 5))
  withr::local_seed(424)
  before <- .Random.seed
  interval <- suppressWarnings(kendall_w(
    x, ci_method = "percentile", B = 400, seed = 222
  ))
  both <- suppressWarnings(kendall_w(
    x, test_method = "permutation", R = 29,
    ci_method = "percentile", B = 400, seed = 222
  ))
  expect_identical(.Random.seed, before)
  limits <- c("ci_lower", "ci_upper")
  expect_identical(
    interval$value[match(limits, interval$term)],
    both$value[match(limits, both$term)]
  )
  expect_warning(
    tied <- kendall_w(cbind(1:2, 1:2), ci_method = "percentile",
      B = 400, seed = 1
    ),
    class = "dmar_bootstrap_insufficient"
  )
  expect_identical(attr(tied, "bootstrap_status"), "insufficient_share")
  expect_equal(attr(tied, "B_used"), 199)
  expect_true(all(is.na(tied$value[match(limits, tied$term)])))
})
