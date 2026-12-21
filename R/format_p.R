#' Format \emph{p}-Values for Display at a Fixed Number of Decimal Places
#'
#' Render a vector of \emph{p}-values as character strings at a fixed
#' number of decimal places (default 4) with a floor label
#' \dQuote{< 10^(-digits_p)} for values too small to express. Never uses
#' scientific notation. This is the package-wide convention for
#' displaying \emph{p}-values used by the \code{\link{dmar_tbl}} print
#' layer, by \code{\link{correlations_test}}, and by the helper
#' display functions \code{\link{print_anova}} and
#' \code{\link{print_summary}}. Exposing it as a user-facing function
#' lets analysts apply the same convention to ad hoc \emph{p}-values
#' that they want to report in prose or in a manually constructed
#' table.
#'
#' The function does not modify the input value; the underlying
#' numeric \emph{p}-value retains full precision and can still be
#' indexed out of whatever object holds it. Only the returned display
#' string is rounded.
#'
#' @param p Numeric vector of probabilities between 0 and 1, inclusive.
#'   Missing values return \code{NA_character_}. A value of \code{NaN}
#'   indicates a failed computation and raises \code{dmar_argument_invalid}.
#' @param digits_p Number of decimal places, a single whole number from 1
#'   to 324, the most decimal places \code{\link[base]{formatC}} writes
#'   (\code{3} and \code{3L} are accepted; \code{3.9} is refused with a
#'   condition of class \code{dmar_argument_invalid}, rather than cut to
#'   3). Default \code{4L}. Values strictly below
#'   \eqn{10^{-\mathrm{digits\_p}}} render as the floor label
#'   \dQuote{< 10^(-digits_p)} (for example \dQuote{< 0.0001} when
#'   \code{digits_p = 4}).
#'
#' @return A character vector of the same length as \code{p}.
#'
#' @author Ken Kelley
#'
#' @seealso \code{\link{print_anova}}, \code{\link{print_summary}},
#'   \code{\link{dmar_tbl}}.
#'
#' @examples
#' # Round to four decimals with a "< 0.0001" floor:
#' format_p(c(0.5, 0.0234, 0.0001234, 1e-10, NA))
#'
#' # Six decimals when more precision is wanted:
#' format_p(0.0001234, digits_p = 6)
#'
#' # Report an ordinary p-value or a bound in prose.
#' p_label <- function(p) {
#'   label <- format_p(p)
#'   if (startsWith(label, "<")) paste("p", label) else paste("p =", label)
#' }
#' fit <- lm(weight ~ Time + Diet, data = ChickWeight)
#' p_values <- coef(summary(fit))[, "Pr(>|t|)"]
#' paste0(
#'   "The Time coefficient was significant (", p_label(p_values[["Time"]]),
#'   ")."
#' )
#' p_label(p_values[["(Intercept)"]])
#'
#' @family reporting utilities
#'
#' @export
format_p <- function(p, digits_p = 4L) {
  if (!is.numeric(p) && !(is.logical(p) && all(is.na(p)))) {
    .dmar_refuse_argument("'p' must be numeric.", arg = "p")
  }
  if (any(is.nan(p))) {
    .dmar_refuse_argument(
      "A p value of NaN indicates a failed computation.",
      arg = "p"
    )
  }
  if (any(p < 0 | p > 1, na.rm = TRUE)) {
    .dmar_refuse_argument("A p value must lie between 0 and 1.", arg = "p")
  }
  if (!is.numeric(digits_p) || length(digits_p) != 1L ||
        !is.finite(digits_p) || digits_p < 1L || digits_p > 324L ||
        digits_p != round(digits_p)) {
    .dmar_refuse_argument(
      c(
        "'digits_p' must be a single positive integer, a whole number of ",
        "decimal places from 1 to 324; ", .dmar_given(digits_p), "."
      ),
      arg = "digits_p", value = digits_p
    )
  }
  dp <- as.integer(digits_p)
  threshold <- 10^(-dp)
  out <- formatC(as.double(p), format = "f", digits = dp)
  # Construct the threshold in decimal notation, including at 324 places,
  # where 10^(-324) is positive but has no double-precision representation.
  decimal_mark <- getOption("OutDec")
  floor_text <- paste0("0", decimal_mark, strrep("0", dp - 1L), "1")
  below <- !is.na(p) & (p == 0 | p < threshold)
  out[below] <- paste("<", floor_text)
  out[is.na(p)] <- NA_character_
  names(out) <- names(p)
  out
}
