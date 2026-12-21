# Verify a scientific qualification is retained by the fitted result and
# is visible when it is printed later, even with run-time messages silenced.
expect_result_note <- function(object, regexp, ..., fixed = FALSE) {
  result <- force(object)
  notes <- attr(result, "analysis_notes", exact = TRUE)
  expect_true(any(grepl(regexp, notes, fixed = fixed)), info = regexp)
  printed <- paste(capture.output(print(result)), collapse = " ")
  expect_match(printed, regexp, ..., fixed = fixed)
  invisible(result)
}

# Retrieve the persisted record for assertions on several clauses or counts.
capture_result_notes <- function(object) {
  result <- force(object)
  attr(result, "analysis_notes", exact = TRUE)
}

# The ladder also records the case counts in its fit-columns footer.
two_stage_case_notes <- function(object) {
  result <- force(object)
  text <- c(
    attr(result, "analysis_notes", exact = TRUE),
    attr(result, "fit_columns", exact = TRUE)
  )
  grep("cases? (are|is) observed on an auxiliary variable", text, value = TRUE)
}

# Native lavaan output uses its own printing methods. Capture only the
# expected DMAR warning and check the same explanation on the object.
expect_native_note <- function(object, regexp) {
  capture <- new.env(parent = emptyenv())
  capture[["caught"]] <- character()
  value <- withCallingHandlers(object, dmar_result_qualified = function(w) {
    if (grepl(regexp, conditionMessage(w))) {
      capture[["caught"]] <- c(capture[["caught"]], conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  })
  expect_length(capture[["caught"]], 1L)
  expect_true(any(grepl(regexp, attr(value, "analysis_notes", exact = TRUE))))
  value
}
