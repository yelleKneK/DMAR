test_that("modified Hartung-Knapp floors q and pools log ratios", {
  y <- c(0.31, 0.32, 0.33, 0.34)
  v <- c(0.03, 0.06, 0.04, 0.05)
  a <- meta_es(y, v, hartung_knapp = "modified")
  get <- function(x, term) x$value[x$term == term]
  expect_lt(attr(a, "hartung_knapp_q"), 1)
  se <- sqrt(1/sum(1/v))
  expect_equal(get(a, "se"), se)
  expect_equal(get(a, "ci_upper"), weighted.mean(y, 1/v) + qt(0.975, 3)*se)
  b <- meta_ratio(y, v, "odds_ratio", hartung_knapp = "modified")
  for (nm in c("estimate", "ci_lower", "ci_upper", "prediction_upper")) {
    expect_equal(get(b, nm), exp(get(a, nm)))
  }
  expect_equal(get(a, "se"), get(b, "se"))
})
test_that("sorting agreement uses the largest competing count and item N", {
  v <- rbind(i1 = c("A", "A", "B", "C", NA), i2 = rep("A", 5))
  out <- substantive_validity(v, c(i2 = "B", i1 = "A"), c("A", "B", "C"))
  expect_equal(out$psa, c(0.5, 0))
  expect_equal(out$csv, c(0.25, -1))
  expect_equal(out$N, c(4, 5))
  expect_equal(out$psa_ci_lower[1], stats::binom.test(2, 4)$conf.int[1])
  expect_true(all(out$csv >= out$csv_ci_lower & out$csv <= out$csv_ci_upper))
})
test_that("influence-based Pearson variance matches numerical reweighting", {
  x <- c(1, 2, 4, 8, 12, 20, 23, 80)
  y <- c(2, 5, 3, 12, -2, 2, 10, 9)
  n <- length(x)
  correlation <- function(w) {
    stats::cov.wt(cbind(x, y),
      wt = w,
      cor = TRUE, method = "ML"
    )$cor[1, 2]
  }
  step <- 1e-6
  gradients <- vapply(seq_len(n), function(i) {
    offsets <- ((seq_len(n) == i) - 1/n)*step
    (correlation(1/n + offsets) - correlation(1/n - offsets))/(2*step)
  }, numeric(1))
  v <- var_r_empirical(x, y)
  expect_equal(v$value[v$term == "var_r"], stats::var(gradients)/n,
    tolerance = 1e-7
  )
  expect_equal(var_r_empirical(100*x, -y)$value[3], v$value[3])
})
test_that("scale keys preserve bounds and observed-weight denominators", {
  x <- data.frame(a = c(1, NA, NA), b = c(5, 2, NA))
  keys <- list(s = c(a = 2, b = -1), t = c(b = 1))
  bounds <- rbind(b = c(1, 5))
  out <- score_scales(x, keys, bounds, min_items = 1L)
  expect_equal(out$score, c(1, 4, NA, 5, 2, NA))
  expect_equal(
    score_scales(x, keys, bounds, statistic = "sum")$score[1:3],
    c(3, NA, NA)
  )
  expect_error(score_scales(x, keys), class = "dmar_refusal")
})

test_that("paired ROC variance uses within-person placement differences", {
  a <- c(3, 4, 4, 9, 2, 5, 1, 5, NA)
  b <- c(2, 4, 7, 5, 3, 2, 7, 2, 4)
  e <- rep(c(TRUE, FALSE, TRUE), c(4, 4, 1))
  fit <- auc_difference(a, b, e)
  matrix_auc <- function(z) {
    outer(z[1:4], z[5:8], ">") +
      outer(z[1:4], z[5:8], "==")/2
  }
  delta <- matrix_auc(a) - matrix_auc(b)
  expect_equal(fit$difference, mean(delta))
  expect_equal(fit$se, sqrt(var(rowMeans(delta))/4 + var(colMeans(delta))/4))
  expect_equal(fit$n_missing, 1L)
  expect_equal(auc_difference(b, a, e)$difference, -fit$difference)
  expect_warning(same <- auc_difference(b, b, e),
    class = "dmar_zero_auc_variance"
  )
  expect_true(is.na(same$ci_upper))
})
