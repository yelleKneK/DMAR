#' Equivalence and Noninferiority for Independent Event Probabilities
#'
#' @description Compare the Newcombe confidence interval for the risk
#'   difference (group 1 minus group 2) with prespecified margins.
#' @inheritParams risk_difference
#' @param prop_diff_lower,prop_diff_upper Positive distances of the lower
#'   and upper bounds from zero. An upper bound alone gives symmetric
#'   margins. A lower bound alone requests only noninferiority, with
#'   upper-margin and equivalence results missing. Both distances must
#'   be at most one.
#' @param alpha_level One-sided significance level for each comparison.
#' @details Equivalence requires the full interval at confidence level
#'   \eqn{1-2\alpha} to lie strictly between the two bounds. A lower
#'   confidence limit exceeding the negative margin establishes
#'   noninferiority. An upper limit below the positive margin establishes
#'   nonsuperiority. An interval entirely above the positive margin or
#'   below the negative margin establishes superiority or inferiority.
#'   Group 1 is favored by higher event probabilities under these labels.
#' @return A fitted table reporting the interval, risk difference, signed
#'   margins and five decisions, coded as zero or one.
#' @references Newcombe, R. G. (1998). Interval estimation for the
#'   difference between independent proportions: Comparison of eleven
#'   methods. \emph{Statistics in Medicine, 17}, 873--890.
#' @examples
#' equivalence_proportion(successes = c(25, 24), n_per_group = c(100, 100),
#'                        prop_diff_upper = 0.15)
#' @export
equivalence_proportion <- function(counts = NULL, successes = NULL,
                                   n_per_group = NULL, prop_diff_lower = NULL,
                                   prop_diff_upper = NULL, alpha_level = 0.05) {
  .dmar_check_alpha_level(alpha_level)
  lower_only <- is.null(prop_diff_upper) && !is.null(prop_diff_lower)
  if (is.null(prop_diff_lower)) prop_diff_lower <- prop_diff_upper
  if (is.null(prop_diff_upper)) prop_diff_upper <- prop_diff_lower
  .prop_diff_margins(prop_diff_lower, prop_diff_upper, alpha_level)
  level <- 1 - 2*alpha_level
  fit <- risk_difference(counts, successes, n_per_group, level)
  limits <- fit$value[match(c("ci_lower", "ci_upper"), fit$term)]
  lo <- limits[1L]
  hi <- limits[2L]
  lower <- -prop_diff_lower
  upper <- if (lower_only) NA_real_ else prop_diff_upper
  .as_dmar_tbl(data.frame(
    term = c("ci_lower", "risk_difference", "ci_upper", "prop_diff_lower",
             "prop_diff_upper", "equivalent", "noninferior", "nonsuperior",
             "superior", "inferior"),
    value = c(lo, fit$value[fit$term == "risk_difference"], hi, lower, upper,
              if (lower_only) NA_real_ else lo > lower && hi < upper,
              lo > lower, hi < upper, lo > upper,
              hi < lower)
  ), conf_level = level)
}

.prop_diff_margins <- function(lower, upper, alpha) {
  for (v in list(lower, upper)) {
    if (!is.numeric(v) || length(v) != 1L || !is.finite(v) ||
          v <= 0 || v > 1) {
      .dmar_refuse_argument("Margin distances must lie in (0, 1].",
                            arg = c("prop_diff_lower", "prop_diff_upper"))
    }
  }
  if (alpha >= 0.5 || 1 - 2*alpha >= 1) {
    .dmar_refuse_argument("The one-sided alpha must give 0 < 1 - 2*alpha < 1.",
                          arg = "alpha_level")
  }
}
