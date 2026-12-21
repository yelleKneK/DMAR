test_that(
  "factor recovery probabilities match independent seeded study analysis",
  {
    skip_if_not_installed("lavaan")
    L <- kronecker(diag(2L), matrix(0.72, 3L))
    N <- 270L
    seen <- integer()
    fixture <- function() {
      z <- matrix(rnorm(N*2L), N)
      x <- as.data.frame(z %*% t(L) + matrix(rnorm(N*6L), N)*sqrt(1 - 0.72^2))
      names(x) <- paste0("x", 1:6)
      suppressWarnings(factor_count(x,
        max_factors = 2L,
        missing = "listwise", G = 0L
      ))
    }
    reference <- withr::with_seed(113L, lapply(1:2, function(i) fixture()))
    withr::local_seed(51L)
    rng <- .Random.seed
    run <- ss_factor_count_recovery(L, N,
      max_factors = 2L, replications = 2L,
      seed = 113L, progress = function(done, total) {
        seen <<- c(seen, done)
        stats::runif(1L)
      }
    )
    expect_identical(.Random.seed, rng)
    expect_identical(seen, 1:2)
    decisions <- attr(run, "decisions")
    for (i in 1:2) {
      fit <- reference[[i]]
      expect_true(all(fit$solution == "proper"))
      expect_identical(
        decisions$selected[decisions$rule == "bic"][i],
        which.min(fit$bic)
      )
      expect_identical(
        decisions$selected[decisions$rule == "rmsea_change"][i],
        if (fit$delta_rmsea[2] >= 0.015) 2L else 1L
      )
    }
    expect_equal(run$probability, run$recovered/run$attempted)
    expect_true(all(run$ci_lower <= run$probability & run$ci_upper >=
                      run$probability))
    expect_error(ss_factor_count_recovery(L, N,
                   max_factors = 2L, replications = 2L,
                   seed = 113L, progress = function(...) FALSE
                 ), class = "dmar_bootstrap_cancelled")
  }
)

test_that(
  base::paste0(
    "ordinal factor-count planning names the rule and refuses unsupported ",
    "designs"
  ),
  {
    L <- kronecker(diag(2L), matrix(0.65, 3L))
    cuts <- rep(list(c(-0.5, 0.2, 0.8)), 6L)
    out <- ss_factor_count_recovery(L, 200L,
      thresholds = cuts,
      rules = "parallel_analysis",
      max_factors = 2L, G = 200L, replications = 2L, seed = 113L
    )
    expect_identical(out$rule, "parallel_analysis")
    expect_equal(out$attempted, 2L)
    expect_true(out$evaluable > 0)
    expect_error(
      ss_factor_count_recovery(L, 20L,
        thresholds = cuts,
        rules = "bic"
      ),
      class = "dmar_argument_invalid"
    )
    expect_error(ss_factor_count_recovery(L*2, 30L),
      class = "dmar_argument_invalid"
    )
    expect_error(ss_factor_count_recovery(L, 20L, phi = matrix(1, 2, 2)),
      class = "dmar_argument_invalid"
    )
    expect_error(ss_factor_count_recovery(L, 20L, thresholds = list(1)),
      class = "dmar_argument_invalid"
    )
  }
)

test_that("Finch stops before a later rebound or later unavailable fit", {
  L <- kronecker(diag(2L), matrix(0.6, 4L))
  testthat::local_mocked_bindings(factor_count = function(...) {
    data.frame(
      factors = 1:4, solution = "proper", bic = c(9, 4, 3, 2),
      rmsea = c(0.12, 0.09, 0.08, 0.04), delta_rmsea = c(NA, 0.03, 0.01, 0.04)
    )
  })
  ans <- ss_factor_count_recovery(L, 80L,
    max_factors = 4L, replications = 2L,
    rules = c("finch_rmsea", "rmsea_change"),
    seed = 91
  )
  expect_equal(ans$recovered, c(2L, 0L))
})

test_that("factor-count planning applies the requested SMC decision", {
  skip_if_not_installed("lavaan")
  L <- kronecker(diag(2L), matrix(0.5, 4L))
  ref <- withr::with_seed(9L, {
    scores <- matrix(rnorm(400L), 200L)
    errors <- matrix(rnorm(1600L), 200L)*sqrt(0.75)
    items <- as.data.frame(scores %*% t(L) + errors)
    names(items) <- paste0("x", seq_len(8L))
    fit <- parallel_analysis(items, communality = "smc", G = 200L)
    list(x = items, eigenvalues = fit$estimate,
         selected = attr(fit, "suggested_factors"))
  })
  expect_identical(ref$selected, 2L)
  ml <- ss_factor_count_recovery(L, 200L, rules = "parallel_analysis",
    max_factors = 2L, replications = 2L, seed = 9L
  )
  expect_identical(attr(ml, "decisions")$selected[1L], 0L)
  factor_table <- factor_count(ref$x, max_factors = 2L,
    communality = "smc", G = 0L
  )
  expect_equal(factor_table$eigenvalue, ref$eigenvalues[1:2], tolerance = 1e-10)
  expect_identical(attr(factor_table, "method")$communality, "smc")
  plan <- ss_factor_count_recovery(L, 200L, rules = "parallel_analysis",
    max_factors = 2L, replications = 2L, communality = "smc", seed = 9L
  )
  expect_identical(attr(plan, "design")$communality, "smc")
  expect_identical(attr(plan, "decisions")$selected[1L], ref$selected)
  expect_equal(plan$attempted, 2L)
})
