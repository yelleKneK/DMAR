test_that("observed criterion SAM slopes and marginal correlations agree", {
  skip_if_not_installed("lavaan")
  blocks <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6),
                 speed = paste0("x", 7:9))
  d <- lavaan::HolzingerSwineford1939
  m <- "visual =~ x1+x2+x3
        textual =~ x4+x5+x6
        speed =~ x7+x8+x9"
  d <- d[stats::complete.cases(d[c(unlist(blocks), "ageyr", "grade")]), ]
  extra <- "ageyr ~ visual + textual + speed + grade"
  result <- sem_sam(paste(m, extra, sep = "\n"), d)
  p <- result[result$op == "~", ]
  expect_equal(p$estimate, c(-0.0714656, -0.3892799, 0.2204660, 1.1417443),
               tolerance = 1e-5)
  expect_true(all(p$stage == "structural"))
  r <- sem_sam_correlations(d, blocks, c("ageyr", "grade"))
  R <- attr(r, "correlations")
  expect_equal(nrow(r), 10L)
  expect_equal(unname(R["ageyr", "grade"]), stats::cor(d$ageyr, d$grade))
  expect_equal(unname(R[c("visual", "textual", "speed"), "ageyr"]),
               c(-0.0084, -0.2358, 0.2544), tolerance = 0.0004)
  expect_equal(r$ci_upper,
               tanh(atanh(r$estimate) + qnorm(0.975)*r$se/(1 - r$estimate^2)))
  expect_false(any(grepl("dmar_observed_", result$term)))
  d$grade[1L] <- NA_real_
  expect_error(sem_sam(paste(m, extra, sep = "\n"), d), "No cases")
  expect_error(sem_sam_correlations(d, blocks, "grade"), "No cases")
})

test_that("structural drift uses common cases and aligned loadings", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939
  f <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6),
            speed = paste0("x", 7:9))
  x <- sem_loading_drift(d, f, "ageyr ~ visual + textual + speed")
  expect_equal(max(abs(x$loadings$difference)), 0.036929, tolerance = 1e-4)
  expect_equal(x$bootstrap$attempted, 0L)
  d$ageyr[c(2, 9)] <- NA_real_
  d$x1[c(3, 11)] <- NA_real_
  d$x2 <- -d$x2
  y <- sem_loading_drift(d, f, "ageyr ~ visual + textual + speed")
  rows <- setdiff(seq_len(nrow(d)), c(2, 3, 9, 11))
  expect_identical(y$rows_used, rows)
  prefiltered <- sem_loading_drift(d[rows, ], f,
                                   "ageyr ~ visual + textual + speed")
  expect_equal(y$loadings, prefiltered$loadings)
  expect_error(sem_loading_drift(d, f, "visual ~ x1"), class = "dmar_refusal")
  expect_error(sem_loading_drift(d, f, "visual ~ absent"),
               class = "dmar_refusal")
})

test_that("paired structural drift counts attempts and restores seeded RNG", {
  skip_if_not_installed("lavaan")
  withr::local_options(list(dmar.bootstrap_exploratory = TRUE))
  d <- lavaan::HolzingerSwineford1939
  f <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6))
  call <- function(callback) {
    suppressWarnings(sem_loading_drift(
      d, f, "ageyr ~ visual + textual", ci_method = "percentile", B = 8L,
      seed = 81, progress = callback
    ))
  }
  set.seed(413)
  before <- .Random.seed
  expect_error(call(function(done, total) done < 2L),
               class = "dmar_bootstrap_cancelled")
  expect_identical(.Random.seed, before)
  counts <- integer()
  x <- call(function(done, total) {
    counts <<- c(counts, done)
    TRUE
  })
  expect_identical(counts, 1:8)
  expect_identical(.Random.seed, before)
  expect_equal(x$bootstrap$attempted, 8)
  expect_equal(x$bootstrap$usable + x$bootstrap$dropped, 8)
  expect_equal(x$loadings, call(NULL)$loadings)
})

test_that("identity variables preserve both stages of SEM uncertainty", {
  skip_if_not_installed("lavaan")
  # Population covariance of two factors, an observed criterion z and
  # a random observed predictor x, all of unit variance.
  V <- matrix(c(1, 0.35, 0.45, 0.28, 0.35, 1, 0.30, -0.18,
                0.45, 0.30, 1, 0.37, 0.28, -0.18, 0.37, 1), 4L)
  L <- matrix(0, 8L, 4L)
  L[1:3, 1L] <- c(1, 0.85, 1.15)
  L[4:6, 2L] <- c(1, 0.75, 0.90)
  L[7:8, 3:4] <- diag(2)
  S <- L %*% V %*% t(L) + diag(c(0.4, 0.5, 0.45, 0.6, 0.4, 0.35, 0, 0))
  N <- 400L
  withr::local_seed(86)
  draw <- scale(matrix(rnorm(N*8L), N), scale = FALSE)
  d <- as.data.frame(draw %*% solve(chol(crossprod(draw)/N)) %*% chol(S))
  names(d) <- c(paste0("y", 1:6), "z", "x")
  model <- "f1 =~ y1+y2+y3; f2 =~ y4+y5+y6; z ~ f1+f2+x"
  out <- sem_sam(model, d)
  slopes <- out[out$op == "~", ]
  expect_equal(slopes$estimate, unname(solve(V[-3, -3], V[-3, 3])),
               tolerance = 1e-6)
  # Differentiate the separate three-indicator ML loadings and mapped
  # joint covariance against vech(S). These are sqrt(diag(J Gamma J'/N))
  # using Gamma[ij,kl] = S[ik]*S[jl] + S[il]*S[jk].
  expect_equal(slopes$se, c(0.05406229, 0.05400734, 0.04686686),
               tolerance = 1e-6)
  blocks <- list(f1 = paste0("y", 1:3), f2 = paste0("y", 4:6))
  r <- sem_sam_correlations(d, blocks, c("z", "x"))
  z <- r[r$lhs %in% names(blocks) & r$rhs == "z", ]
  expect_equal(z$estimate, c(0.45, 0.30), tolerance = 1e-6)
  expect_equal(z$se, c(0.04345595, 0.04998866), tolerance = 1e-6)
})

test_that("SAM identifies nested and overlapping measurement blocks", {
  skip_if_not_installed("lavaan")
  withr::local_seed(187644)
  N <- 1200L
  g <- rnorm(N)
  fs <- vapply(c(0.7, 0.8, 0.65), function(a) {
    a*g + sqrt(1 - a^2)*rnorm(N)
  }, numeric(N))
  y <- 0.4*g + rnorm(N)
  f <- cbind(fs, y)
  d <- as.data.frame(vapply(seq_len(12), function(i) {
    f[, ceiling(i/3)]*c(0.9, 0.8, 0.7)[1 + (i - 1) %% 3] + 0.5*rnorm(N)
  }, numeric(N)))
  names(d) <- paste0("x", 1:12)
  blocks <- "a =~ x1+x2+x3; b =~ x4+x5+x6; c =~ x7+x8+x9; y =~ x10+x11+x12"
  m <- paste(blocks, "g =~ a+b+c; y ~ g", sep = ";")
  x <- sem_sam(m, d)
  expect_identical(attr(x, "method")$sam_method, "local")
  expect_identical(attr(x, "method")$second_order_factors, "g")
  pe <- lavaan::parameterEstimates(attr(x, "fit"), remove_step1 = FALSE)
  expect_identical(x$stage, ifelse(pe$step == 1L, "measurement", "structural"))
  direct <- lavaan::sam(m, d, sam_method = "local", se = "twostep",
                        mm_args = list(estimator = "ML", bounds = "none"))
  slope <- function(fit) {
    p <- lavaan::parameterEstimates(fit)
    p[p$op == "~", c("est", "se")]
  }
  expect_equal(slope(attr(x, "fit")), slope(direct), tolerance = 1e-6)
  bifactor <- paste(blocks, "g =~ x1+x2+x3+x4+x5+x6+x7+x8+x9; y ~ g",
                    sep = ";")
  expect_error(sem_sam(bifactor, d), "global SAM explicitly")
  expect_error(sem_sam(paste(m, "y ~ a", sep = ";"), d), "first-order facet")
  expect_error(sem_sam(sub("g =~ a\\+b\\+c", "g =~ a+b+x16", m), d),
               "distinct first-order factors")
})

test_that("explicit two-block SAM FIML accounts for each informative row", {
  skip_if_not_installed("lavaan")
  d <- lavaan::HolzingerSwineford1939
  d[1:35, paste0("x", 4:6)] <- NA_real_
  d[40:45, c("x2", "x6")] <- NA_real_
  d[51, paste0("x", 1:6)] <- NA_real_
  model <- "a =~ x1+x2+x3; b =~ x4+x5+x6; b ~ a"
  x <- sem_sam(model, d, missing = "fiml")
  expect_equal(attr(x, "sample_counts"),
               c(supplied = 301, informative = 300, complete = 259,
                 empty = 1, both_blocks = 265))
  expect_identical(attr(x, "rows_used"), setdiff(1:301, 51L))
  expect_equal(attr(x, "block_counts")$observed, c(300, 265))
  expect_equal(attr(x, "block_counts")$complete, c(294, 259))
  direct <- lavaan::sam(model, d[-51, ], missing = "ml", sam_method = "local",
                        se = "twostep", mm_args = list(
                          estimator = "ML", bounds = "none", missing = "ml"
                        ))
  pe <- lavaan::parameterEstimates(direct, remove_step1 = FALSE)
  expect_equal(x$estimate, pe$est, tolerance = 1e-6)
  expect_equal(x$se, pe$se, tolerance = 1e-6)
  expect_error(sem_sam(model, d), "No cases were deleted")
  expect_error(sem_sam(model, d, estimator = "MLR", missing = "fiml"),
               "normal-theory ML")
  d$z <- seq_len(nrow(d))
  missing_error <- expect_error(
    sem_sam(paste(model, "b ~ z", sep = ";"), d, missing = "fiml"),
    "Observed structural variables require complete data",
    class = "dmar_argument_invalid"
  )
  expect_identical(missing_error$arg, "missing")
  d[1:150, paste0("x", 1:3)] <- NA_real_
  d[151:301, paste0("x", 4:6)] <- NA_real_
  expect_error(sem_sam(model, d, missing = "fiml"), "jointly observed cases")
})
