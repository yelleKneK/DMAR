#' Risk Difference, Risk Ratio and Odds Ratio for Two Independent Groups
#'
#' @description Estimate the difference or ratio of two event
#'   probabilities, or the ratio of their odds. Group 1 is compared
#'   with group 2. The observed sample proportions are used for each
#'   point estimate.
#' @param counts A two-by-two frequency table. Rows are groups 1 and 2,
#'   columns are events and non-events, in that order.
#' @param successes,n_per_group Alternatively, two event counts and two
#'   positive group sizes, supplied in group order.
#' @param conf_level Nominal confidence level.
#' @details The risk difference is \eqn{p_1-p_2}, with Newcombe's
#'   method 10 combining the independent groups' Wilson score limits.
#'   The risk ratio is \eqn{p_1/p_2}, with limits from inversion of
#'   Koopman's asymptotic score test. The nuisance event probability
#'   is estimated under each proposed ratio. The odds ratio is the
#'   cross-product ratio, with a central conditional exact confidence
#'   interval computed by \code{stats::fisher.test()}.
#'
#'   These methods need independent observations. Use
#'   \code{\link{ci_proportion_paired}} for a paired design. A zero
#'   event count in one group can produce a zero or infinite ratio.
#'   If neither group has an event, the risk ratio is undefined and
#'   its confidence set is \eqn{[0,\infty)}. The same applies to the
#'   odds ratio if the event is constant over both groups. No cell
#'   correction is applied.
#' @return A fitted \code{\link{dmar_tbl}} holding the lower limit,
#'   point estimate, upper limit, and event count and size of each
#'   group. A ratio unidentified by the sample has estimate \code{NA}.
#' @references Newcombe, R. G. (1998). Interval estimation for the
#'   difference between independent proportions: Comparison of eleven
#'   methods. \emph{Statistics in Medicine, 17}, 873--890.
#'
#'   Koopman, P. A. R. (1984). Confidence intervals for the ratio of two
#'   binomial proportions. \emph{Biometrics, 40}, 513--517.
#'
#'   Fagerland, M. W., Lydersen, S., & Laake, P. (2015). Recommended
#'   confidence intervals for two independent binomial proportions.
#'   \emph{Statistical Methods in Medical Research, 24}, 224--254.
#'   \doi{10.1177/0962280211415469}
#' @examples
#' groups <- rbind(c(12, 48), c(22, 38))
#' risk_difference(groups)
#' risk_ratio(groups)
#' odds_ratio(groups)
#' @export
risk_difference <- function(counts = NULL, successes = NULL,
                            n_per_group = NULL, conf_level = 0.95) {
  .dmar_check_conf_level(conf_level)
  counts <- .binary_counts(counts, successes, n_per_group)
  n <- rowSums(counts)
  p <- counts[, 1L]/n
  limits <- .rd_bounds(p[1L], p[2L], n[1L], n[2L],
                       stats::qnorm((1 - conf_level)/2, lower.tail = FALSE))
  .binary_effect_table("risk_difference", p[1L] - p[2L],
                       limits$lower, limits$upper, counts, conf_level)
}

#' @rdname risk_difference
#' @export
risk_ratio <- function(counts = NULL, successes = NULL,
                       n_per_group = NULL, conf_level = 0.95) {
  .dmar_check_conf_level(conf_level)
  counts <- .binary_counts(counts, successes, n_per_group)
  n <- rowSums(counts)
  x <- counts[, 1L]
  p <- x/n
  estimate <- if (sum(x) == 0) NA_real_ else p[1L]/p[2L]
  z <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)
  limits <- .rr_bounds(x, n, z)
  .binary_effect_table("risk_ratio", estimate, limits[1L], limits[2L],
                       counts, conf_level)
}

#' @rdname risk_difference
#' @export
odds_ratio <- function(counts = NULL, successes = NULL,
                       n_per_group = NULL, conf_level = 0.95) {
  .dmar_check_conf_level(conf_level)
  counts <- .binary_counts(counts, successes, n_per_group)
  if (sum(counts) > .Machine$integer.max) {
    .dmar_refuse_argument("The exact odds calculation needs integer margins.",
                          arg = "counts")
  }
  if (any(colSums(counts) == 0)) {
    limits <- c(0, Inf)
    estimate <- NA_real_
  } else {
    estimate <- (counts[1L, 1L]*counts[2L, 2L])/
      (counts[1L, 2L]*counts[2L, 1L])
    limits <- stats::fisher.test(counts, conf.level = conf_level)$conf.int
  }
  .binary_effect_table("odds_ratio", estimate, limits[1L], limits[2L],
                       counts, conf_level)
}
