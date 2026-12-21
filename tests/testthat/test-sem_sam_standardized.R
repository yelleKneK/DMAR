test_that("standardized SAM slopes use the fitted construct total variances", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939
  f <- list(v = paste0("x", 1:3), t = paste0("x", 4:6),
            s = paste0("x", 7:9))
  x <- sem_sam_standardized(d, f, "s")
  R <- attr(sem_sam_correlations(d, f), "correlations")
  beta <- solve(R[c("v", "t"), c("v", "t")], R[c("v", "t"), "s"])
  expect_equal(x$estimate, unname(beta), tolerance = 1e-5)
  expect_true(all(is.na(x$ci_lower)))
  expect_null(attr(x, "bootstrap"))
  one <- sem_sam_standardized(d, f[c("v", "s")], "s")
  expect_equal(one$estimate, R["s", "v"], tolerance = 1e-5)
  expect_error(sem_sam_standardized(d, f, "bad"), "one outcome")
  d$x1[2] <- NA_real_
  expect_error(sem_sam_standardized(d, f, "s"), "complete data")
})

test_that("SAM reports attempted draws and restores the supplied seed", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939
  f <- list(v = paste0("x", 1:3), t = paste0("x", 4:6))
  withr::local_seed(4444)
  previous <- .Random.seed
  done <- integer(0)
  cb <- function(completed, total) {
    done <<- c(done, completed)
    completed < 2
  }
  expect_error(sem_sam_standardized(d, f, "t", "percentile", B = 401,
                                    seed = 98, progress = cb),
               class = "dmar_bootstrap_cancelled")
  expect_identical(done, 1:2)
  expect_identical(previous, .Random.seed)
})
