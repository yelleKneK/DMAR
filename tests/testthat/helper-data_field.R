# Inputs to numerical reference calculations must supply each requested field.
read_test_field <- function(x, name) {
  if (sum(names(x) == name, na.rm = TRUE) != 1L) {
    stop("Expected exactly one test data field named ", name, call. = FALSE)
  }
  x[[name]]
}
