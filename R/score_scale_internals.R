# A common power of two preserves binary digits when changing units.
# On ordinary scales leave the existing floating-point calculation alone.
.score_scale <- function(largest) {
  if (!is.finite(largest) || largest == 0 ||
        (largest >= 2^-200 && largest <= 2^200)) return(1)
  2^min(1023, floor(log2(largest)))
}

# Multiply successively: unit^4 itself can overflow even when x*unit^4
# is representable. Distinguish an exact zero from underflow on return.
.score_restore <- function(x, unit, power, quantity) {
  result <- x
  if (unit != 1) {
    for (i in seq_len(power)) result <- result*unit
  }
  if (any(!is.finite(result)) || any(result == 0 & x != 0)) {
    .dmar_refuse(c("The ", quantity, " cannot be represented in the ",
                   "supplied score units. Rescale the scores and try again."),
                 "numeric_range", quantity = quantity)
  }
  result
}
