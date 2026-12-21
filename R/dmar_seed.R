# A supplied seed is a scalar whole number within R's integer range.
# Validate it even when the selected method does not draw random numbers.
.dmar_check_seed <- function(seed) {
  if (is.null(seed)) {
    return(invisible(NULL))
  }
  if (!is.numeric(seed) || length(seed) != 1L || !is.null(dim(seed)) ||
        !is.finite(seed) || seed != trunc(seed) ||
        abs(seed) > .Machine[["integer.max"]]) {
    .dmar_refuse_argument(
      c(
        "'seed' must be a single number or NULL. Supply a whole number ",
        "between -2147483647 and 2147483647."
      ),
      arg = "seed"
    )
  }
  invisible(seed)
}

# Set the caller's seed within its current function and restore its state on
# return. A NULL seed keeps draws on the caller's existing stream.
.dmar_local_seed <- function(seed, envir = parent.frame()) {
  .dmar_check_seed(seed)
  if (!is.null(seed)) {
    withr::local_seed(as.integer(seed), .local_envir = envir)
  }
  invisible(seed)
}
