#' Confidence Interval for the Difference Between Two Paired Proportions
#'
#' Computes a confidence interval for the difference between two
#' proportions measured on the same units, \eqn{\psi = p_x - p_y}: two
#' diagnostic procedures applied to the same patients, the proportion of
#' students answering an item correctly before and after instruction, or
#' two raters' rates of assigning a category to the same cases. The two
#' outcomes of a unit are correlated, so the interval for two independent
#' proportions does not apply. The default is the score interval of Tango
#' (1998), which inverts the score test of Nam (1997). It stays inside
#' \eqn{[-1, 1]} and is defined when no pair is discordant. When
#' discordant pairs are rare, as in the case worked through under
#' Details, it covers the difference more often than its nominal level,
#' erring on the conservative side, where the familiar Wald interval
#' falls well short of that level.
#'
#' @details
#' Both intervals use large-sample approximations and assume independent units,
#' each observed under both conditions. Coverage depends on the two
#' probabilities of discordant outcomes and the number of pairs. The example
#' below gives coverage for specified population probabilities, which are
#' unknown in an application.
#'
#' \strong{Only the discordant pairs carry the difference.} Classify the
#' \eqn{N} units by their pair of outcomes: \eqn{n_{11}} succeed under
#' both conditions, \eqn{n_{10}} under \code{x} only, \eqn{n_{01}} under
#' \code{y} only, and \eqn{n_{00}} under neither. The two proportions are
#' \eqn{(n_{11} + n_{10})/N} and \eqn{(n_{11} + n_{01})/N}, so
#' \eqn{n_{11}} cancels from their difference,
#' \eqn{\hat\psi = (n_{10} - n_{01})/N}{psi-hat = (n_10 - n_01)/N}, and
#' the concordant units enter only through \eqn{N}. That is why the
#' counts interface asks for \code{n_10}, \code{n_01}, and \code{N} and
#' nothing more. The variance of the per-unit difference,
#' \eqn{p_{10} + p_{01} - \psi^2}, depends on
#' a discordant probability as well as on \eqn{\psi}, so for inference on
#' \eqn{\psi} the probability \eqn{p_{01}} is a nuisance parameter.
#'
#' \strong{The score interval.} For a hypothesized difference
#' \eqn{\psi_0} the score statistic is
#' \deqn{Z(\psi_0) = \frac{n_{10} - n_{01} - N\psi_0}
#'   {\sqrt{N\{2\tilde p_{01} + \psi_0(1 - \psi_0)\}}},}{Z(psi_0) =
#'   (n_10 - n_01 - N psi_0) / sqrt(N [2 p~_01 + psi_0 (1 - psi_0)]),}
#' where \eqn{\tilde p_{01}}{p~_01} is the maximum likelihood estimate of
#' \eqn{p_{01}} under the restriction \eqn{p_{10} - p_{01} = \psi_0}, the
#' larger root of a quadratic (Nam, 1997, equations 1 and 3). The
#' denominator is \eqn{N} times the variance of the per-unit difference,
#' evaluated at the restricted estimates rather than at the observed
#' proportions. With \eqn{\alpha} = 1 - \code{conf_level}, the lower limit
#' is the value of \eqn{\psi_0} at which \eqn{Z(\psi_0) = z_{1-\alpha/2}}
#' and the upper limit the value at which \eqn{Z(\psi_0) = -z_{1-\alpha/2}},
#' found by root finding. At \eqn{\psi_0 = 0} the statistic is McNemar's,
#' \eqn{(n_{10} - n_{01})/\sqrt{n_{10} + n_{01}}}{(n_10 - n_01) /
#' sqrt(n_10 + n_01)}, so the score interval excludes 0 exactly when
#' McNemar's test without a continuity correction rejects at level
#' \eqn{\alpha}: the interval extends that test to every other value of
#' the difference. With no discordant pair the limits are
#' \eqn{\mp z^2/(N + z^2)}{-/+ z^2/(N + z^2)}, with \eqn{z = z_{1-\alpha/2}},
#' an interval whose width reflects the \eqn{N} units observed rather
#' than a width of zero.
#'
#' \strong{The Wald interval.} The interval
#' \eqn{\hat\psi \pm z_{1-\alpha/2}\{(n_{10} + n_{01})/N -
#' \hat\psi^2\}^{1/2}/\sqrt{N}}{psi-hat +/- z_(1-alpha/2) sqrt([(n_10 +
#' n_01)/N - psi-hat^2] / N)}
#' estimates the variance at the observed proportions instead, and is
#' available for instruction and comparison. With few discordant pairs it
#' is too short: it has zero width when no pair is discordant, and it can
#' extend beyond \eqn{[-1, 1]}. Nam (1997) found by simulation that the
#' test it inverts rejects more often than its nominal level, while the
#' score test holds close to the nominal level and tends to the
#' conservative side. Summing over every possible table with
#' \eqn{p_{10} = .03}, \eqn{p_{01} = .01}, and \eqn{N = 50}, the 95\%
#' score interval covers \eqn{\psi} with probability .986 and the 95\%
#' Wald interval with probability .779.
#'
#' \strong{Noninferiority and equivalence.} The limits of a
#' 100(1 - 2\eqn{\alpha})\% interval are one-sided
#' 100(1 - \eqn{\alpha})\% confidence bounds, so \code{conf_level = 0.90}
#' gives the interval that \code{\link{equivalence_proportion_paired}}
#' reads against its bounds at \code{alpha_level = 0.05}.
#'
#' @param x,y Numeric or logical vectors of the same length, one element
#'   per unit, coded 1 (success) and 0 (failure): the outcome of each unit
#'   under the first condition (\code{x}) and the second (\code{y}). A pair
#'   with a missing value in either vector is dropped. Supply either
#'   \code{x} and \code{y} or the three counts, not both.
#' @param n_10 Number of units that succeed under \code{x} and fail under
#'   \code{y}.
#' @param n_01 Number of units that fail under \code{x} and succeed under
#'   \code{y}.
#' @param N Number of units (pairs), at least \code{n_10 + n_01}.
#' @param conf_level Nominal confidence level. Defaults to 0.95. A
#'   \code{conf_level} of 0.90 gives the interval whose limits are the one-sided
#'   95\% bounds read in noninferiority and equivalence decisions.
#'   A numeric level must be greater than 0 and less than 1.
#' @param method \code{"score"} (default; Tango, 1998) or \code{"wald"}.
#'
#' @return A \code{data.frame} (class \code{\link{dmar_tbl}}) with rows
#'   \code{ci_lower}, \code{difference} (\eqn{\hat\psi}{psi-hat}),
#'   \code{ci_upper}, \code{n_10}, \code{n_01}, and \code{N}, so the
#'   point estimate sits between its confidence limits. The confidence
#'   level is the \code{conf_level} attribute and the interval's method
#'   the \code{method} attribute.
#'
#' @template fitted_table_identity
#' @references
#' McNeil, B. J., Keeler, E., & Adelstein, S. J. (1975). Primer on
#'   certain elements of medical decision making. \emph{New England
#'   Journal of Medicine, 293}(5), 211--215.
#'   \doi{10.1056/NEJM197507312930501}
#'
#' Nam, J.-m. (1997). Establishing equivalence of two treatments and
#'   sample size requirements in matched-pairs design. \emph{Biometrics,
#'   53}(4), 1422--1430. \doi{10.2307/2533508}
#'
#' Tango, T. (1998). Equivalence test and confidence interval for the
#'   difference in proportions for the paired-sample design.
#'   \emph{Statistics in Medicine, 17}(8), 891--908.
#'   \doi{10.1002/(SICI)1097-0258(19980430)17:8<891::AID-SIM780>3.0.CO;2-B}
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{equivalence_proportion_paired}} for noninferiority
#'   and equivalence tests on the same difference;
#'   \code{\link{ci_proportion}} for a single proportion;
#'   \code{\link{responder_analysis}} for two independent proportions;
#'   \code{\link[stats]{mcnemar.test}} for the test of no difference.
#'
#' @family confidence intervals
#'
#' @keywords htest
#'
#' @examples
#' # Liver scan data from McNeil, Keeler, and Adelstein (1975), the
#' # example of Nam (1997, p. 1427): 344 patients classified as positive
#' # or negative by scan (x) and by pathology (y). Only the 32 and 27
#' # patients on whom the two disagree inform the difference in the
#' # positive rates.
#' liver <- matrix(c(231, 27, 32, 54),
#'   nrow = 2,
#'   dimnames = list(
#'     scan = c("positive", "negative"),
#'     pathology = c("positive", "negative")
#'   )
#' )
#' liver
#' ci_proportion_paired(
#'   n_10 = liver["positive", "negative"],
#'   n_01 = liver["negative", "positive"],
#'   N = sum(liver)
#' )
#'
#' # From raw outcomes: two judges assign the same 200 cases to one of
#' # three diagnoses. diagnosis_agreement holds one row per cell of their
#' # agreement table, so repeating each row by its frequency gives one row
#' # per case. Compare the proportions of personality disorder diagnoses
#' # assigned by Judge A (x) and Judge B (y).
#' cases <- diagnosis_agreement[rep(
#'   seq_len(nrow(diagnosis_agreement)),
#'   diagnosis_agreement$frequency
#' ), ]
#' ci_proportion_paired(
#'   x = cases$judge_a == "Personality disorder",
#'   y = cases$judge_b == "Personality disorder"
#' )
#'
#' # When the two conditions agree on all 40 units, the Wald interval has
#' # zero width, as though the difference were known exactly; the score
#' # interval still reflects how few units were observed.
#' ci_proportion_paired(n_10 = 0, n_01 = 0, N = 40)
#' ci_proportion_paired(n_10 = 0, n_01 = 0, N = 40, method = "wald")
#'
#' @export
ci_proportion_paired <- function(x = NULL, y = NULL, n_10 = NULL,
                                 n_01 = NULL, N = NULL, conf_level = 0.95,
                                 method = c("score", "wald")) {
  if (!missing(method)) {
    .dmar_check_method(method, "method")
  }
  method <- match.arg(method)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
        is.na(conf_level) || conf_level <= 0 || conf_level >= 1) {
    .dmar_refuse_argument(
      "'conf_level' must be a single number in (0, 1).",
      arg = "conf_level"
    )
  }
  k <- .paired_rd_counts(x, y, n_10, n_01, N)
  n_10 <- k[["n_10"]]
  n_01 <- k[["n_01"]]
  N <- k[["N"]]
  est <- (n_10 - n_01)/N
  q <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)
  lims <- if (method == "score") {
    .paired_rd_score_limits(n_10, n_01, N, q)
  } else {
    hw <- q*sqrt(max((n_10 + n_01)/N - est^2, 0)/N)
    c(est - hw, est + hw)
  }
  out <- .as_dmar_tbl(data.frame(
    term = c(
      "ci_lower", "difference", "ci_upper",
      "n_10", "n_01", "N"
    ),
    value = c(lims[1L], est, lims[2L], n_10, n_01, N),
    stringsAsFactors = FALSE
  ), conf_level = conf_level)
  attr(out, "method") <- method
  .dmar_seal_result(out)
}
