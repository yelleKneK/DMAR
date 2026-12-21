test_that("standalone and joint FIML keep the appropriate cases", {
  skip_if_not_installed("lavaan")
  blocks <- list(A = paste0("x", 1:3), B = paste0("x", 4:6),
                 C = paste0("x", 7:9))
  d <- lavaan::HolzingerSwineford1939[unlist(blocks, use.names = FALSE)]
  d[1:25, blocks$A] <- NA_real_
  d[26:45, blocks$B] <- NA_real_
  d[46:55, blocks$C] <- NA_real_
  d[56, ] <- NA_real_
  answer <- fa_compare_loadings(d, blocks, missing = "fiml")
  expect_identical(answer$sample$rows_by_fit$A, setdiff(seq_len(nrow(d)),
                                                        c(1:25, 56L)))
  expect_equal(answer$sample$N_complete, nrow(d) - 56)
  expect_equal(answer$model_fit$N, nrow(d) - c(26, 21, 11, 1))
  expect_true(all(is.na(answer$discriminant$htmt)))
  x <- lavaan::cfa("A =~ x1+x2+x3", data = d[-c(1:25, 56), ],
                   missing = "ml")
  joint <- lavaan::cfa("A =~ x1+x2+x3\nB =~ x4+x5+x6\nC =~ x7+x8+x9",
                       data = d[-56, ], missing = "ml")
  ref <- function(f) abs(lavaan::lavInspect(f, "std")$lambda["x2", "A"])
  expect_equal(answer$loadings$difference[2], ref(joint) - ref(x),
               tolerance = 1e-5)
  expect_error(fa_compare_loadings(d, blocks, missing = "fiml",
                                   compare_efa = TRUE), "complete-case")
})

test_that("FIML resamples every supplied person, including empty records", {
  skip_if_not_installed("lavaan")
  blocks <- list(A = paste0("x", 1:3), B = paste0("x", 4:6))
  d <- lavaan::HolzingerSwineford1939[unlist(blocks, use.names = FALSE)]
  d[1:20, ] <- NA_real_
  fit_model <- .compare_loading_model
  local_mocked_bindings(.compare_loading_model = function(data, blocks, syntax,
                                                          observed, fiml) {
    if (!observed) {
      expect_identical(nrow(data), nrow(d))
      expect_true(any(rowSums(!is.na(data)) == 0L))
      stop("checked the paired sampling frame")
    }
    fit_model(data, blocks, syntax, observed, fiml)
  })
  expect_error(fa_compare_loadings(d, blocks, "percentile", B = 400L,
                                   seed = 17L, missing = "fiml"),
               "checked the paired sampling frame")
})

test_that("three-block SAM counts the common overlap once", {
  skip_if_not_installed("lavaan")
  model <- "A =~ x1+x2+x3\nB =~ x4+x5+x6\nC =~ x7+x8+x9\nC ~ A+B"
  d <- lavaan::HolzingerSwineford1939[paste0("x", 1:9)]
  d[1:5, 1:3] <- NA_real_
  d[6:9, 4:6] <- NA_real_
  z <- suppressWarnings(sem_sam(model, d, missing = "fiml"))
  expect_equal(unname(attr(z, "sample_counts")["all_blocks"]), nrow(d) - 9L)
  expect_identical(attr(z, "method")$se, "twostep")
  expect_equal(nrow(attr(z, "block_counts")), 3)
})
