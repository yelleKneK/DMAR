#' Stratified Alpha for a Sum of Distinct Subscales
#'
#' Estimate the reliability of the unit-weighted sum of all selected items.
#' Each subscale supplies its own coefficient alpha and observed score variance.
#' @param data Data frame of independent respondents with numeric item scores.
#' @param subscales Named list of disjoint item sets. Each subscale must have
#'   at least two items. Supply scores already keyed in the intended direction.
#' @param B Number of attempted case-bootstrap resamples.
#' @param conf_level Nominal confidence level.
#' @param ci_method Percentile or bias-corrected and accelerated case bootstrap.
#' @param progress Optional callback accepting attempted and total resamples.
#' @param seed Optional seed preserving the caller's random-number stream.
#' @details On one common complete-case sample, the estimate is one minus
#'   the sum of the subscale error variances divided by the variance of the
#'   total score. A subscale's estimated error variance is its observed score
#'   variance times one minus its alpha. The population interpretation assumes
#'   uncorrelated errors across subscales. Resampling participants preserves
#'   the associations between their subscale scores.
#' @return A table giving the estimate, percentile or BCa interval and sample
#'   size. The subscales attribute reports each score variance, alpha and
#'   contribution to error variance. Bootstrap diagnostics accompany the result.
#' @references Cronbach, L. J., \enc{Schönemann}{Schoenemann}, P., & McKie, D.
#'   (1965). Alpha coefficients for stratified-parallel tests.
#'   \emph{Educational and Psychological Measurement, 25}(2), 291--312.
#'   \doi{10.1177/001316446502500201}
#' @examples
#' sets <- list(first = paste0("x", 1:3), second = paste0("x", 4:6))
#' reliability_alpha_stratified(lavaan::HolzingerSwineford1939, sets,
#'   B = 400L,
#'   seed = 4
#' )
#' @export
reliability_alpha_stratified <- function(data, subscales, B = 1000L,
                                         conf_level = 0.95,
                                         ci_method = c("percentile", "bca"),
                                         progress = NULL, seed = NULL) {
  .dmar_check_conf_level(conf_level)
  if (!missing(ci_method)) .dmar_check_method(ci_method, "ci_method")
  ci_method <- match.arg(ci_method)
  B <- .dmar_check_B(B,
    kind = if (ci_method == "bca") "bca" else "quantile",
    tail = (1 - conf_level)/2, conf_level = conf_level
  )
  if (!is.data.frame(data) || anyDuplicated(names(data)) ||
    !is.list(subscales) || length(subscales) < 2L ||
    is.null(names(subscales)) || anyNA(names(subscales)) ||
    any(!nzchar(names(subscales))) || anyDuplicated(names(subscales)) ||
    !all(vapply(
      subscales, function(x) is.character(x) && length(x) >= 2L,
      logical(1)
    ))) {
    .dmar_refuse_argument(
      base::c(
        "Supply a named list of at least two subscales with at least two ",
        "item names each."
      ),
      arg = "subscales"
    )
  }
  items <- unlist(subscales, use.names = FALSE)
  if (anyNA(items) || anyDuplicated(items) || any(!items %in% names(data))) {
    .dmar_refuse_argument("Subscales require distinct known item names.",
      arg = "subscales"
    )
  }
  d <- data[items]
  valid <- function(x) {
    is.numeric(x) && !is.complex(x) && is.null(dim(
      x
    )) && !any(is.infinite(x))
  }
  if (!all(vapply(d, valid, logical(1)))) {
    .dmar_refuse_argument(
      "Supply numeric item scores with finite or missing values.",
      arg = "data"
    )
  }
  rows <- which(stats::complete.cases(d))
  if (length(rows) < 3L) .dmar_refuse_argument(
    "At least three complete respondents are required.",
    arg = "data"
  )
  d <- as.matrix(d[rows, , drop = FALSE])
  components <- function(S) {
    vapply(subscales, function(names) {
      sub <- S[names, names, drop = FALSE]
      a <- .alpha_from_S(sub)
      c(variance = sum(sub), alpha = a, error_variance = sum(sub)*(1 - a))
    }, numeric(3))
  }
  stat <- function(x) {
    S <- stats::cov(x)
    .relia_check_composite(S)
    1 - sum(components(S)["error_variance", ])/sum(S)
  }
  estimate <- stat(d)
  ci <- .bootstrap_ci(d, stat, B, conf_level, ci_method, seed,
    progress = progress,
    fun = "reliability_alpha_stratified"
  )
  out <- data.frame(
    term = c("estimate", "ci_lower", "ci_upper", "N"),
    value = c(estimate, ci$lower, ci$upper, nrow(d))
  )
  attr(out, "bootstrap") <- ci$bootstrap
  attr(out, "rows_used") <- rows
  attr(out, "subscales") <- data.frame(
    subscale = names(subscales),
    t(components(stats::cov(d))), row.names = NULL
  )
  .as_dmar_tbl(out, conf_level = conf_level)
}
