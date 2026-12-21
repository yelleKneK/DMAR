# Compare numerical references with relative and near-zero absolute tolerances.
expect_close <- function(x, reference, rel = 1e-10, absolute = NULL,
                         abs_zero = 0) {
  testthat::expect_identical(dim(x), dim(reference))
  testthat::expect_identical(length(x), length(reference))
  testthat::expect_identical(is.na(x), is.na(reference))
  testthat::expect_identical(is.nan(x), is.nan(reference))
  infinite <- is.infinite(reference)
  testthat::expect_identical(is.infinite(x), infinite)
  testthat::expect_identical(x[infinite] > 0, reference[infinite] > 0)
  finite <- is.finite(reference)
  error <- abs(x[finite] - reference[finite])
  if (!is.null(absolute)) {
    testthat::expect_lte(max(c(0, error)), absolute)
  } else {
    zero <- reference[finite] == 0
    relative <- error[!zero]/abs(reference[finite][!zero])
    testthat::expect_lte(max(c(0, relative)), rel)
    testthat::expect_lte(max(c(0, error[zero])), abs_zero)
  }
}

# `published` is the text the source prints, one entry for each value; an
# entry for a value the source rounded from an exact midpoint lists both
# spellings, as in list("0.84", c("0.12", "0.13")).
expect_printed <- function(x, published, k, decimal_mark = ".") {
  published <- as.list(published)
  is_text <- function(entry) {
    is.character(entry) && length(entry) > 0L && !anyNA(entry)
  }
  valid <- is.numeric(x) && length(x) > 0L && length(published) == length(x) &&
    all(vapply(published, is_text, logical(1L)))
  if (!valid) {
    stop("Give numeric results and one printed-text entry for each value.")
  }
  shown <- formatC(x, format = "f", digits = k, decimal.mark = decimal_mark)
  wrong <- !vapply(
    seq_along(shown), function(i) shown[[i]] %in% published[[i]], logical(1L)
  )
  testthat::expect(
    !any(wrong),
    paste0(
      "Printed ", shown[wrong], " where the source prints ",
      vapply(published[wrong], paste, "", collapse = " or "),
      collapse = "; "
    )
  )
}
