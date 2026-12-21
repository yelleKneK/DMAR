#' Paired Difference Between the Areas Under Two ROC Curves
#'
#' Compare two scoring rules applied to the same people. DeLong's empirical
#' covariance accounts for the dependence between the two ROC areas.
#' @param score_1,score_2 Numeric vectors of scores in the same case order.
#'   For both scores larger means more evidence for the event. Reverse the
#'   sign of an oppositely oriented score before the call.
#' @param event Logical vector identifying the event and control groups.
#' @param conf_level Nominal confidence level. Default 0.95.
#' @details People must be independent. The calculation uses common complete
#'   cases across the outcome and both scores. Each case-control tie counts
#'   one half. The variance is the sample variance of within-case placement
#'   differences divided by the number of cases plus its control analogue.
#'   The two-sided Wald limits use the standard normal reference and are
#'   intersected with the attainable range. Very small groups can give poor
#'   coverage. When the empirical variance is zero, the point estimate is
#'   retained and the limits and p-value are missing.
#' @return One row giving group sizes, omitted count, both empirical areas,
#'   the first minus the second area, its standard error, limits and p-value.
#' @references DeLong, E. R., DeLong, D. M., & Clarke-Pearson, D. L. (1988).
#'   Comparing the areas under two or more correlated receiver operating
#'   characteristic curves: A nonparametric approach.
#'   \emph{Biometrics, 44}, 837--845. \doi{10.2307/2531595}
#' @seealso \code{\link{auc_by_cluster}}, \code{\link{vargha_delaney_A}}
#' @examples
#' auc_difference(
#'   c(1, 2, 5, 6, 3, 4), c(1, 4, 2, 6, 3, 5),
#'   c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE)
#' )
#' @export
auc_difference <- function(score_1, score_2, event, conf_level = 0.95) {
  .dmar_check_conf_level(conf_level)
  numeric_score <- function(x) {
    is.numeric(x) && is.null(dim(x)) &&
      !any(is.infinite(x))
  }
  if (!numeric_score(score_1) || !numeric_score(score_2) ||
        !is.logical(event) || !is.null(dim(event)) ||
        length(score_1) != length(event) || length(score_2) != length(event)) {
    .dmar_refuse_argument(
      "Supply paired finite or missing scores and logical events.",
      arg = c("score_1", "score_2", "event")
    )
  }
  keep <- stats::complete.cases(score_1, score_2, event)
  cases <- keep & event
  controls <- keep & !event
  n1 <- sum(cases)
  n0 <- sum(controls)
  if (min(n1, n0) < 2L) {
    .dmar_refuse_argument(
      "Two complete people in each outcome group are required.",
      arg = "event"
    )
  }
  first <- .dominance_placements(score_1[cases], score_1[controls])
  second <- .dominance_placements(score_2[cases], score_2[controls])
  auc_1 <- mean(first$V_10)
  auc_2 <- mean(second$V_10)
  difference <- auc_1 - auc_2
  se <- sqrt(stats::var(first$V_10 - second$V_10)/n1 +
               stats::var(first$V_01 - second$V_01)/n0)
  lower <- upper <- p <- NA_real_
  if (se > 0) {
    half <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)*se
    lower <- max(-1, difference - half)
    upper <- min(1, difference + half)
    p <- 2*stats::pnorm(-abs(difference/se))
  } else {
    .dmar_warn("The empirical variance of the paired AUC difference is zero.",
      "zero_auc_variance",
      n_cases = n1, n_controls = n0
    )
  }
  .as_dmar_tbl(data.frame(
    n_cases = n1, n_controls = n0,
    n_missing = sum(!keep), auc_1 = auc_1, auc_2 = auc_2,
    difference = difference, se = se, ci_lower = lower, ci_upper = upper,
    p_value = p
  ), conf_level = conf_level, p_terms = "p_value")
}
