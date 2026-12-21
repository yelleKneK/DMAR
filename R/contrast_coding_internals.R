# Level labels shared by effects, Helmert and polynomial contrasts.
.normalize_levels <- function(levels) {
  if (is.factor(levels)) {
    return(levels(levels))
  }
  if (is.character(levels)) {
    return(levels)
  }
  if (is.numeric(levels) && length(levels) == 1L && levels >= 2L) {
    return(paste0("L", seq_len(levels)))
  }
  .dmar_refuse_argument(
    "'levels' must be a character vector, factor, or single positive integer.",
    arg = "levels"
  )
}
