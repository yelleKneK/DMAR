#' Common-Language Effect Size for a Correlation
#'
#' Compute the probability that an outcome passes a specified percentile
#' in the direction of the association, given that the predictor exceeds
#' its specified percentile. Liu, Carlson, and Kelley (2019) define this
#' effect under a bivariate normal model. The default cutoffs are the means.
#'
#' @param r Pearson correlation in [-1, 1]. A sample correlation gives
#'   the plug-in estimate. For a jointly normal outcome and its model
#'   prediction, the multiple correlation can also be supplied.
#' @param x_percentile Marginal percentile of the predictor X, expressed as
#'   a proportion from 0 up to but excluding 1. The conditioning event is
#'   X above this cutoff. At zero the entire population qualifies.
#' @param y_percentile Marginal percentile of the outcome measured in the
#'   direction of association, from 0 to 1. For nonnegative r, the event is
#'   Y above this percentile. For negative r, the event is Y below percentile
#'   1 - y_percentile. For example, .8 identifies the upper fifth when r is
#'   positive and the lower fifth when r is negative.
#'
#' @details For standardized X and Y, use Y directly when r is nonnegative
#'   and reverse its sign when r is negative. The result is the bivariate
#'   normal probability that X and the oriented Y both exceed their cutoffs,
#'   divided by the probability that X exceeds its cutoff (Equations 7--9).
#'   At the means, this is 0.5 + asin(abs(r))/pi. The conditioning event
#'   selects an interval of X values. A given X exactly equal to the cutoff
#'   defines a different population. A bivariate normal model is required
#'   to determine these probabilities from a correlation alone.
#'
#'   Supply scalars or equal-length vectors. Scalar inputs apply to all
#'   rows. The sign and the returned outcome tail identify the direction
#'   even when opposite correlations yield the same strength of association.
#'
#' @return A fitted table with one row per input combination.
#'   The columns are the input correlation and percentiles,
#'   \code{y_cutoff_percentile} on the original Y scale, \code{y_tail}
#'   (above or below), \code{unconditional_probability} of the outcome
#'   event before selecting on X, and \code{cles}, its conditional probability.
#' @references Liu, X. S., Carlson, R., and Kelley, K. (2019). Common
#'   language effect size for correlations. \emph{The Journal of General
#'   Psychology, 146}(3), 325--338. \doi{10.1080/00221309.2019.1585321}
#' @seealso \code{\link{cles}}, \code{\link{ci_r}}
#' @examples
#' # Example 1: chances of an above-average son's height given an
#' # above-average father's height.
#' cles_r(.40)
#'
#' # Table 1: ASVAB above the selected percentile given ACT above 22.
#' cles_r(.767,
#'   x_percentile = stats::pnorm((22 - 20.9)/4.8),
#'   y_percentile = seq(.2, .8, by = .1)
#' )
#'
#' # X in its upper half, and Y in its lower fifth.
#' cles_r(-.60, y_percentile = .80)
#' @export
cles_r <- function(r, x_percentile = 0.5, y_percentile = 0.5) {
  inputs <- list(
    r = r, x_percentile = x_percentile, y_percentile =
      y_percentile
  )
  for (name in names(inputs)) {
    x <- inputs[[name]]
    if (!is.numeric(x) || !is.null(dim(x)) || !length(x) || any(!is.finite(
      x
    ))) {
      .dmar_refuse_argument(
        paste0(
          "Supply a nonempty finite numeric vector for ", name, "."
        ),
        arg = name
      )
    }
  }
  sizes <- lengths(inputs)
  n <- max(sizes)
  if (any(sizes != 1L & sizes != n)) {
    .dmar_refuse_argument(
      "Supply scalar or equal-length correlations and percentiles.",
      arg = NULL
    )
  }
  if (any(abs(r) > 1)) {
    .dmar_refuse_argument("The correlation must be between -1 and 1.",
      arg = "r"
    )
  }
  if (any(x_percentile < 0 | x_percentile >= 1)) {
    .dmar_refuse_argument(
      "The conditioning percentile must be at least 0 and less than 1.",
      arg = "x_percentile"
    )
  }
  if (any(y_percentile < 0 | y_percentile > 1)) {
    .dmar_refuse_argument("The outcome percentile must be between 0 and 1.",
      arg = "y_percentile"
    )
  }
  r <- rep_len(r, n)
  x_percentile <- rep_len(x_percentile, n)
  y_percentile <- rep_len(y_percentile, n)
  prob_x <- 1 - x_percentile
  prob_y <- 1 - y_percentile
  joint <- .pbinorm(
    -stats::qnorm(x_percentile), -stats::qnorm(y_percentile),
    abs(r)
  )
  conditional <- pmin(1, pmax(0, joint/prob_x))
  out <- data.frame(
    r = r, x_percentile = x_percentile, y_percentile =
      y_percentile,
    y_cutoff_percentile = ifelse(r < 0, 1 - y_percentile, y_percentile),
    y_tail = ifelse(r < 0, "below", "above"), unconditional_probability =
      prob_y,
    cles = conditional
  )
  .as_dmar_tbl(out)
}
