#' Number Needed to Treat From a Risk Difference and Its Interval
#'
#' @description Transform a risk difference and, optionally, its interval
#'   to the signed reciprocal scale. Positive values indicate more
#'   events in group 1; whether those events are beneficial is determined
#'   by the outcome definition.
#' @param difference A risk difference in [-1, 1].
#' @param ci_lower,ci_upper Optional risk-difference confidence limits
#'   supplied together in ascending order.
#' @return A fitted table with a signed \code{nnt} estimate, and one row
#'   per connected part of the confidence set, with columns
#'   \code{ci_lower} and \code{ci_upper}. At zero difference the point
#'   estimate is infinite. An interval spanning zero produces two
#'   disjoint unbounded intervals. Without input limits, output limits
#'   are missing.
#' @references Altman, D. G. (1998). Confidence intervals for the number
#'   needed to treat. \emph{BMJ, 317}, 1309--1312.
#'   \doi{10.1136/bmj.317.7168.1309}
#' @examples
#' nnt_from_risk_difference(0.10, -0.05, 0.25)
#' @export
nnt_from_risk_difference <- function(difference, ci_lower = NULL,
                                     ci_upper = NULL) {
  args <- list(difference = difference, ci_lower = ci_lower,
               ci_upper = ci_upper)
  for (name in names(args)) {
    x <- args[[name]]
    if (name != "difference" && is.null(x)) next
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || abs(x) > 1) {
      .dmar_refuse_argument("Supply a risk difference and limits in [-1, 1].",
                            arg = name)
    }
  }
  if (is.null(ci_lower) != is.null(ci_upper) ||
        (!is.null(ci_lower) && ci_lower > ci_upper)) {
    .dmar_refuse_argument("Give both limits together, in ascending order.",
                          arg = c("ci_lower", "ci_upper"))
  }
  if (is.null(ci_lower)) {
    limits <- data.frame(lower = NA_real_, upper = NA_real_)
  } else {
    limits <- .nnt_intervals(ci_lower, ci_upper)
  }
  .as_dmar_tbl(data.frame(nnt = if (difference == 0) Inf else 1/difference,
                          ci_lower = limits$lower, ci_upper = limits$upper))
}

.nnt_intervals <- function(lo, hi) {
  if (lo > 0 || hi < 0) return(data.frame(lower = 1/hi, upper = 1/lo))
  if (lo == 0 && hi == 0) return(data.frame(lower = Inf, upper = Inf))
  lower <- c(if (lo < 0) -Inf, if (hi > 0) 1/hi)
  upper <- c(if (lo < 0) 1/lo, if (hi > 0) Inf)
  data.frame(lower = lower, upper = upper)
}
