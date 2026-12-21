test_that("a supplied scalar choice cannot silently select the first method", {
  cases <- list(
    list(fn = mixed_anova, arg = "A_type", choices = c("fixed", "random")),
    list(fn = adjusted_means, arg = "weights", choices = c(
      "equal",
      "proportional"
    )),
    list(
      fn = measurement_alignment, arg = "alignment",
      choices = c("fixed", "free")
    ),
    list(fn = mlmr, arg = "boot_type", choices = c("ordinary", "bollen.stine")),
    list(fn = contrast_test, arg = "adjust", choices = c("none", "holm")),
    list(fn = cv_bryant_paulson, arg = "procedure", choices = c(
      "tukey",
      "duncan"
    ))
  )
  for (case in cases) {
    for (given in list(case$choices, NA_character_, character(), TRUE, NULL)) {
      args <- stats::setNames(list(given), case$arg)
      e <- expect_error(do.call(case$fn, args), class = "dmar_argument_invalid")
      expect_identical(e$arg, case$arg)
    }
  }
})

test_that("the simultaneous Scheffe label retains the author's accent", {
  x <- data.frame(ci_adjustment = "scheffe")
  label <- .simultaneous_phrase(x)
  expect_identical(enc2utf8(label), ", simultaneous interval (Scheff\u00e9)")
})

test_that("CFA and meta-analysis wrappers resolve their own omitted choices", {
  items <- c("x1", "x2", "x3", "x4", "x5", "x6")
  loading <- cbind(c(rep(0.7, 3), rep(0, 3)), c(rep(0, 3), rep(0.6, 3)))
  latent <- matrix(c(1, 0.4, 0.4, 1), 2, 2)
  S <- loading %*% latent %*% t(loading) + diag(c(rep(0.51, 3), rep(0.64, 3)))
  dimnames(S) <- list(items, items)
  one <- cfa_1(S = S[1:3, 1:3], N = 301)
  two <- cfa_2(S = S, N = 301, factor_1 = items[1:3], factor_2 = items[4:6])
  expect_s3_class(one, "dmar_tbl")
  expect_s3_class(two, "dmar_tbl")
  expect_error(cfa_1(output = c("verbose", "measurement")),
    class = "dmar_argument_invalid"
  )
  expect_error(cfa_2(output = NULL), class = "dmar_argument_invalid")
  data <- c(0.1, 0.3, 0.5)
  n <- c(25L, 35L, 50L)
  expect_identical(meta_smd(data, n, n), meta_smd(data, n, n, method = "reml"))
  expect_error(meta_smd(data, n, n, method = c("reml", "pm", "dl", "fe")),
    class = "dmar_argument_invalid"
  )
})
