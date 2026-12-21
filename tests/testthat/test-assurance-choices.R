test_that("centered scores and summaries have a scale-invariant CV refusal", {
  x <- c(-2, -1, 0, 1, 2) + 1e-16
  for (unit in c(1e-10, 1, 1e10)) {
    v <- unit*x
    expect_error(ci_cv(data = v), class = "dmar_argument_invalid")
    expect_error(ci_cv(mean = mean(v), sd = sd(v), N = length(v)),
      class = "dmar_argument_invalid"
    )
    good <- (1:8)*unit*1e-100
    expect_equal(ci_cv(data = good)$value, ci_cv(
      mean = mean(good),
      sd = sd(good), N = 8
    )$value)
  }
})
test_that(
  "R squared analytic assurance consistently states its median boundary",
  {
    at <- function(p) {
      ss_aipe_R2(
        true_R2 = 0.12, p = 3, width = 0.5, assurance = p,
        method = "analytic"
      )
    }
    expect_error(at(0.49), "0.50")
    expect_error(at(0.495), "0.50")
    expect_s3_class(suppressWarnings(at(0.50)), "dmar_tbl")
    expect_error(at(1), class = "dmar_refusal")
  }
)
test_that("pooled AUC counts tied pairs and resamples entire clusters", {
  e <- rep(c(TRUE, FALSE, TRUE), 12)
  d <- rep(1:12, each = 3)
  x <- (seq_along(d)*7) %% 13
  call <- function(pr = NULL) {
    auc_pooled(x, e, d,
      B = 400, seed = 3,
      progress = pr
    )
  }
  fit <- call()
  expected <- outer(x[e], x[!e], "-")
  expect_equal(fit$auc, mean(expected > 0) + 0.5*mean(expected == 0))
  expect_equal(fit$discordant_pairs, sum(expected < 0))
  expect_equal(fit$sampling_units, 12L)
  expect_error(call(function(i, n) i < 10), class = "dmar_bootstrap_cancelled")
  expect_equal(call()$ci_lower, fit$ci_lower)
  set.seed(3)
  ref <- replicate(400, {
    ids <- sample.int(12, replace = TRUE)
    rows <- unlist(lapply(ids, function(k) which(d == k)), use.names = FALSE)
    cmp <- outer(x[rows][e[rows]], x[rows][!e[rows]], "-")
    mean(cmp > 0) + 0.5*mean(cmp == 0)
  })
  expect_equal(c(fit$ci_lower, fit$ci_upper), unname(quantile(ref, c(
    0.025,
    0.975
  ))))
})
