test_that("observed item correlations and deletions use the same scored rows", {
  skip_if_not_installed("lavaan")
  x <- lavaan::HolzingerSwineford1939[paste0("x", 1:5)]
  x$x1[1:4] <- NA
  clean <- stats::na.omit(x)
  got <- item_diagnostics(x, omega = TRUE)
  expect_identical(attr(got, "sample_basis")$n_used, nrow(clean))
  for (j in seq_len(ncol(x))) {
    others <- clean[-j]
    expect_equal(got$item_total[j], cor(clean[[j]], rowSums(clean)))
    expect_equal(got$corrected_item_total[j], cor(clean[[j]], rowSums(others)))
    alpha <- reliability_alpha(data = others, ci_method = "none")
    omega <- reliability_omega(data = others, ci_method = "none")
    expect_equal(got$alpha_if_dropped[j], alpha$value[alpha$term == "estimate"])
    expect_equal(got$omega_if_dropped[j], omega$value[omega$term == "estimate"])
  }
  pattern <- rbind(x3 = c(0.4, 0.4), x2 = c(0.8, 0), x1 = c(0, 0))
  complex <- item_diagnostics(clean[1:3], pattern = pattern)
  expect_equal(complex$complexity, c(NA, 1, 2))
  expect_error(item_diagnostics(clean, pattern = pattern),
    class = "dmar_argument_invalid"
  )
  small <- item_diagnostics(clean[1:3], omega = TRUE)
  expect_true(all(is.na(small$omega_if_dropped)))
  expect_true(all(nzchar(small$omega_diagnostic)))
  x$x5 <- 0
  expect_true(is.na(item_diagnostics(x)$corrected_item_total[5L]))
  expect_error(item_diagnostics(x[1:2]), class = "dmar_argument_invalid")
})

test_that("mixed correlation matrices retain thresholds and each pair's N", {
  skip_if_not_installed("lavaan")
  withr::local_seed(113L)
  z <- stats::rnorm(400L)
  x <- data.frame(
    n = z, q = ordered(cut(z + rnorm(400), c(
      -Inf, -0.3, 0.6,
      Inf
    ))),
    a = as.integer(z + rnorm(400) > 0),
    b = as.integer(z + rnorm(400) > 0.2), m = rnorm(400)
  )
  x$a[1:20] <- NA
  x$q[21:45] <- NA
  got <- item_correlations(x, ordered = c("a", "b"), missing = "pairwise")
  R <- attr(got, "correlation")
  expect_equal(unname(diag(R)), rep(1, 5))
  expect_identical(got$n, as.integer(crossprod(!is.na(x))[upper.tri(R)]))
  expect_setequal(got$method, c(
    "pearson", "polyserial", "polychoric",
    "tetrachoric"
  ))
  expect_equal(R["n", "m"], cor(x$n, x$m))
  t <- attr(got, "thresholds")
  q <- t[t$item == "q", ]
  expect_equal(q$threshold, unname(qnorm(cumsum(prop.table(table(x$q)))[1:2])))
  expect_equal(q$n, rep(375, 2))
  joint <- item_correlations(x, ordered = c("a", "b"))
  expect_equal(unique(joint$n), 355)
  expect_equal(attr(joint, "sample_basis")$n_used, 355)
  pair <- item_correlations(x[c("n", "m")])
  expect_equal(pair$correlation, cor(x$n, x$m))
  expect_error(item_correlations(x, ordered = "absent"),
    class = "dmar_argument_invalid"
  )
  expect_error(item_correlations(x[1:2, ], ordered = TRUE),
    class = "dmar_argument_invalid"
  )
})
