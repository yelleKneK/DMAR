#' Confidence Interval for a Single Proportion
#'
#' Estimates the probability of success from the number of successes in a
#' fixed number of independent trials with a common success probability.
#' The default Wilson (1927) score interval stays inside [0, 1] and has
#' positive width even when no trial succeeds or every trial succeeds.
#'
#' @param successes Number of successes, a single non-negative integer.
#' @param N Number of trials, a single positive integer at least
#'   \code{successes}.
#' @param conf_level Nominal confidence level, strictly between 0 and 1.
#'   Defaults to 0.95.
#' @param method \code{"wilson"} (default) or \code{"wald"}.
#'
#' @details
#' Both methods approximate the binomial sampling distribution. Coverage is the
#' probability, over repeated samples at a fixed true success probability, that
#' the procedure includes that probability. The integer success count makes
#' coverage vary with the unknown probability. For a nominal 95\% interval,
#' coverage averaged over a uniformly distributed true probability is .954 at
#' \emph{N} = 10 and .953 at \emph{N} = 20 for the Wilson interval, compared
#' with .769 and .846 for the Wald interval. At some true probabilities near 0
#' or 1, Wilson coverage falls to about .84. The Wald interval has zero width at
#' zero or all successes and is available for instruction and comparison. See
#' Brown, Cai, and DasGupta (2001).
#'
#' @return A \code{data.frame} (class \code{\link{dmar_tbl}}) with rows
#'   \code{ci_lower}, \code{proportion}, \code{ci_upper},
#'   \code{successes}, and \code{N}, so the point estimate sits between
#'   its confidence limits.
#'
#' @template fitted_table_identity
#' @references
#' Brown, L. D., Cai, T. T., & DasGupta, A. (2001). Interval estimation
#'   for a binomial proportion. \emph{Statistical Science, 16}(2),
#'   101--133. \doi{10.1214/ss/1009213286}
#'
#' Wilson, E. B. (1927). Probable inference, the law of succession, and
#'   statistical inference. \emph{Journal of the American Statistical
#'   Association, 22}(158), 209--212.
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{responder_analysis}}, which uses this interval for
#'   each group's responder proportion.
#'
#' @family confidence intervals
#'
#' @keywords htest
#'
#' @examples
#' ci_proportion(successes = 17, N = 50)
#'
#' # The Wilson interval stays inside [0, 1] even at the boundary.
#' ci_proportion(successes = 0, N = 20)
#'
#' @export
#' @importFrom stats qnorm
ci_proportion <- function(successes, N, conf_level = 0.95,
                          method = c("wilson", "wald")) {
  if (!missing(method)) {
    .dmar_check_method(method, "method")
  }
  method <- match.arg(method)
  if (
    !is.numeric(successes) || length(successes) != 1L ||
      !is.finite(successes) || successes < 0 || successes != round(successes)
  ) {
    .dmar_refuse_argument(
      "'successes' must be a single non-negative integer.",
      arg = "successes"
    )
  }
  if (!is.numeric(N) || length(N) != 1L || !is.finite(N) || N < 1 ||
        N != round(N) || successes > N) {
    .dmar_refuse_argument(
      "'N' must be a single positive integer at least 'successes'.",
      arg = c("N", "successes")
    )
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
        is.na(conf_level) || conf_level <= 0 || conf_level >= 1) {
    .dmar_refuse_argument(
      "'conf_level' must be a single number in (0, 1).",
      arg = "conf_level"
    )
  }
  p <- successes/N
  z <- qnorm((1 - conf_level)/2, lower.tail = FALSE)
  if (method == "wilson") {
    bounds <- .wilson_prop_bounds(p, N, z)
    lims <- c(bounds$lower, bounds$upper)
  } else {
    hw <- z*sqrt(p*(1 - p)/N)
    lims <- c(p - hw, p + hw)
  }
  .as_dmar_tbl(data.frame(
    term = c("ci_lower", "proportion", "ci_upper", "successes", "N"),
    value = c(lims[1], p, lims[2], successes, N),
    stringsAsFactors = FALSE
  ), conf_level = conf_level)
}
