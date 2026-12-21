#' Confidence Interval for the Noncentrality Parameter of a Noncentral Chi
#' Square Distribution
#'
#' Finds the noncentrality parameters of a noncentral chi square distribution
#' that bracket an observed chi square value with the requested tail
#' probabilities, giving a confidence interval on the population noncentrality
#' parameter. Together with \code{\link{ci_nc_t}} and
#' \code{\link{ci_nc_F}}, this is one of the low-level noncentral
#' distribution workhorses on which the \code{ci_*} confidence interval
#' functions are built; most analyses reach it through those functions rather
#' than calling it directly.
#' The function corresponds to \code{conf.limits.nc.chisq()} in MBESS; its
#' name places it in the \code{ci_*} family because a confidence interval is
#' what it computes.
#'
#' @param chisq The observed chi square value
#' @param conf_level Nominal confidence level (default \code{0.95}) for a
#'   symmetric interval.
#'   A numeric level must be greater than 0 and less than 1.
#' @param df The degrees of freedom
#' @param alpha_lower The proportion of values beyond the lower limit (cannot be
#'   used with \code{conf_level})
#' @param alpha_upper The proportion of values beyond the upper limit (cannot be
#'   used with \code{conf_level})
#' @param tol A finite positive convergence tolerance passed to
#'   \code{\link[stats]{uniroot}}
#' @param verbose Logical. The default, \code{TRUE}, returns and prints the
#'   tail probabilities alongside the values. Use \code{FALSE} to omit
#'   those probabilities from the returned table.
#' @param \dots Additional arguments forwarded to \code{\link[stats]{uniroot}}
#'
#' @details
#' Each confidence limit is the noncentrality parameter \eqn{\lambda \ge 0} of a
#' noncentral chi square distribution with \code{df} degrees of freedom whose
#' appropriate tail at the observed \code{chisq} contains the requested
#' probability:
#' \itemize{
#'   \item the lower limit satisfies \eqn{P(X \ge \mathtt{chisq}) =
#'   \mathtt{alpha\_lower}};
#'   \item the upper limit satisfies \eqn{P(X \le \mathtt{chisq}) =
#'   \mathtt{alpha\_upper}}.
#' }
#' The two conditions run in opposite directions in \eqn{\lambda}: the
#' lower-tail probability \eqn{P(X \le \mathtt{chisq})} is continuous
#' and strictly decreasing in the noncentrality parameter, so the upper-tail
#' probability \eqn{P(X \ge \mathtt{chisq})} is continuous and strictly
#' increasing in it. The lower limit is the \eqn{\lambda} at which the upper
#' tail has grown to \code{alpha_lower}, and the upper limit is the
#' \eqn{\lambda} at which the lower tail has shrunk to \code{alpha_upper}.
#' Each is therefore the unique non-negative root of a one-dimensional
#' equation. The root search compares log probabilities in the requested
#' tail and widens its bracket as needed. For tail areas below 0.0001 it
#' sums the central-distribution mixture, with an omitted Poisson mass of
#' at most twice the requested tail area times \eqn{10^{-14}}. A search
#' that would require more than 250001 mixture terms stops with a
#' \code{dmar_computation_failed} condition.
#'
#' Because the noncentrality parameter is bounded below by zero, the lower limit
#' is set to zero whenever the observed \code{chisq} is smaller than the
#' \code{alpha_lower} critical value of the central chi square distribution
#' (i.e., the data is consistent with \eqn{\lambda = 0} at the requested
#' confidence level). A warning is issued in that case, and the achieved
#' probabilities reported in the output reflect the actual values at
#' \eqn{\lambda = 0}.
#'
#' Symmetrically, when the observed \code{chisq} is so small that even
#' at \eqn{\lambda = 0} the lower-tail probability is already below
#' \code{alpha_upper}, no \eqn{\lambda \ge 0} places as much as
#' \code{alpha_upper} mass at or below \code{chisq}; the upper limit is
#' undefined and is returned as \code{NA}, with a warning.
#'
#' For a tail area of at least 0.0001 and a noncentrality above
#' \eqn{10^5}, the distribution function is summed
#' directly as the Poisson mixture of central chi square distributions it
#' is, \eqn{P(X \le x) = \sum_j \pi_j(\lambda/2) P(\chi^2_{df + 2j} \le
#' x)}, where \eqn{\pi_j(\mu)} is the Poisson probability of \eqn{j} with
#' mean \eqn{\mu}, over the terms that carry all but \eqn{10^{-17}} of the
#' Poisson mass in each tail. R's \code{\link[stats:Chisquare]{pchisq()}}
#' loses accuracy above about \eqn{10^5}, as its help page warns, and above
#' about \eqn{2 \times 10^6} its series stops before it reaches the bulk of
#' the Poisson weights, which once collapsed both limits to a single value
#' below the statistic. For these ordinary tail areas at noncentralities
#' up to \eqn{10^5}, the calculation uses \code{pchisq()}.
#'
#' @return
#' A clamped lower bound signals the additional warning class
#' \code{dmar_nc_lower_boundary}. An unavailable upper bound signals
#' \code{dmar_nc_upper_unavailable}. The existing distribution-specific
#' warning classes also apply.
#' A fitted \code{\link{dmar_tbl}} with one row per confidence limit and no
#' point estimate. The nominal \code{conf_level} and requested
#' \code{alpha_lower} and \code{alpha_upper} are numeric columns. The
#' \code{result_id} identifies the calculation. For a tail specification
#' whose sub-unit level rounds to one in double precision, \code{conf_level}
#' is \code{NA_real_} and the two tail areas give the nominal level exactly
#' as one minus their sum. The \code{noncentral_reference} attribute
#' records the distribution, observed statistic and degrees of freedom.
#' \code{tidy()} retains both limit rows. \code{glance()} places their
#' endpoints side by side. The scientific columns are:
#' \item{term}{Either \code{"ci_lower"} or \code{"ci_upper"}.}
#' \item{value}{The noncentrality parameter at that limit. \code{0} when
#' \code{alpha_lower = 0} or the lower limit is unattainable; \code{Inf} when
#' \code{alpha_upper = 0}; \code{NA} when the observed \code{chisq} is so small
#' that even at \eqn{\lambda = 0} the lower-tail probability is already below
#' \code{alpha_upper}, so the upper limit is undefined (a warning is issued).}
#' \item{prob_less}{(\code{verbose = TRUE}) The probability \eqn{P(X \le
#' \mathtt{chisq})} that an observation from the noncentral chi square
#' distribution centered at the row's limit falls at or below the observed
#' \code{chisq}.}
#' \item{prob_greater}{(\code{verbose = TRUE}) The complementary probability
#' \eqn{P(X \ge \mathtt{chisq})}. For a positive finite lower limit this equals
#' \code{alpha_lower} on the \code{ci_lower} row. At a zero limit both
#' probabilities are those of the central distribution. At a positive finite
#' upper limit it equals \eqn{1 - \mathtt{alpha\_upper}} on the \code{ci_upper}
#' row.}
#'
#' @references
#' Cumming, G., & Finch, S. (2001). A primer on the understanding, use, and
#'   calculation of confidence intervals that are based on central and
#'   noncentral distributions. \emph{Educational and Psychological
#'   Measurement, 61}(4), 532--574. \doi{10.1177/0013164401614002}
#'
#' Kelley, K. (2007). Confidence intervals for standardized effect sizes:
#' Theory, application, and implementation. \emph{Journal of Statistical
#' Software, 20}(8), 1--24. \doi{10.18637/jss.v020.i08}
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso
#' \code{\link{ci_nc_t}}, \code{\link{ci_nc_F}},
#' \code{\link[stats:Chisquare]{stats::pchisq()}},
#' \code{\link[stats:Chisquare]{stats::qchisq()}}, \code{\link[stats]{uniroot}}
#'
#' @examples
#' # A typical call to the function.
#' ci_nc_chisq(chisq = 30, conf_level = 0.95, df = 15)
#'
#' # A one-sided (upper) confidence interval.
#' ci_nc_chisq(
#'   chisq = 30, alpha_lower = 0, alpha_upper = 0.05,
#'   conf_level = NULL, df = 15
#' )
#'
#' @keywords design multivariate regression
#'
#' @family noncentral distribution confidence intervals
#'
#' @export
#' @importFrom stats pchisq uniroot

ci_nc_chisq <- function(chisq = NULL, conf_level = 0.95, df = NULL,
                        alpha_lower = NULL, alpha_upper = NULL, tol = 1e-9,
                        verbose = TRUE, ...) {
  .dmar_check_flag(verbose, "verbose")
  .dmar_check_spellings(sys.call(), ...names(), names(formals(sys.function())))
  .dmar_check_conf_level(conf_level, null_ok = TRUE)
  .dmar_check_ncp_options(alpha_lower, alpha_upper, tol)
  .dmar_check_numbers("ci_nc_chisq", c("chisq", "df", "tol"))
  if (is.null(chisq)) {
    .dmar_refuse_argument(
      "You must specify 'chisq'.",
      arg = "chisq"
    )
  }
  if (chisq < 0) {
    .dmar_refuse_argument(
      "'chisq' must be non-negative.",
      arg = "chisq"
    )
  }
  if (is.null(df)) {
    .dmar_refuse_argument(
      "You must specify the degrees of freedom ('df').",
      arg = "df"
    )
  }

  alphas_supplied <- !is.null(alpha_lower) || !is.null(alpha_upper)
  if (!is.null(conf_level) && alphas_supplied) {
    .dmar_refuse_argument(
      base::c(
        "Specify either 'conf_level' or both of 'alpha_lower' and 'alpha_",
        "upper'; you cannot mix them."
      ),
      arg = c("conf_level", "alpha_lower", "alpha_upper")
    )
  }
  if (is.null(conf_level)) {
    if (is.null(alpha_lower) || is.null(alpha_upper)) {
      .dmar_refuse_argument(
        base::c(
          "When 'conf_level' is NULL, both 'alpha_lower' and 'alpha_",
          "upper' must be specified."
        ),
        arg = c("conf_level", "alpha_lower", "alpha_upper")
      )
    }
  } else {
    if (conf_level <= 0 || conf_level >= 1) {
      .dmar_refuse_argument(
        "'conf_level' must be between 0 and 1.",
        arg = "conf_level"
      )
    }
    alpha_lower <- alpha_upper <- (1 - conf_level)/2
  }
  if (alpha_lower < 0 || alpha_upper < 0 || alpha_lower + alpha_upper >= 1) {
    .dmar_refuse_argument(
      base::c(
        "'alpha_lower' and 'alpha_upper' must be non-negative and sum to ",
        "less than 1."
      ),
      arg = c("alpha_lower", "alpha_upper")
    )
  }

  # The mean of a noncentral chi square is df + lambda, so a bracket of order
  # max(chisq, df) * 4 puts the root well inside; uniroot's extendInt
  # widens it if not.
  bracket_right <- max(chisq*4, df*4, 100)

  central_lower_tail <- stats::pchisq(chisq, df)
  central_upper_tail <- stats::pchisq(chisq, df, lower.tail = FALSE)
  log_tail <- function(lambda, lower, target) {
    .dmar_nchisq_log_tail(chisq, df, lambda, lower, target)
  }

  if (alpha_lower == 0 || central_upper_tail == alpha_lower) {
    lower_ncp <- 0
    achieved_alpha_lower <- central_upper_tail
  } else if (central_upper_tail > alpha_lower) {
    # chisq is not significant at alpha_lower under H0; no lambda > 0 puts
    # as little as alpha_lower mass beyond chisq, since the noncentral
    # chi square's upper-tail mass at chisq increases with lambda.
    .dmar_warn(
      base::c(
        "The observed chisq is below the alpha_lower critical value of ",
        "the central chi square distribution; the lower noncentrality ",
        "limit has been clamped to 0 and the reported 'prob_greater' on ",
        "the ci_lower row reflects the actual upper-tail probability at ",
        "lambda = 0."
      ),
      "result_qualified", extra_class = "dmar_nc_lower_boundary"
    )
    lower_ncp <- 0
    achieved_alpha_lower <- central_upper_tail
  } else {
    lower_ncp <- suppressWarnings(uniroot(
      function(candidate_ncp) {
        log_tail(candidate_ncp, FALSE, alpha_lower) - log(alpha_lower)
      },
      interval = c(0, bracket_right),
      tol = tol,
      extendInt = "upX",
      ...
    ))[["root"]]
    achieved_alpha_lower <- exp(log_tail(lower_ncp, FALSE, alpha_lower))
  }

  if (alpha_upper == 0) {
    upper_ncp <- Inf
    achieved_alpha_upper <- 0
  } else if (central_lower_tail == alpha_upper ||
               chisq == stats::qchisq(alpha_upper, df)) {
    # The central quantile itself has noncentrality zero. Its CDF may
    # round to either side of the target when computed in reverse.
    upper_ncp <- 0
    achieved_alpha_upper <- central_lower_tail
  } else if (central_lower_tail < alpha_upper) {
    .dmar_warn(
      base::c(
        "The observed chisq is so small that even at lambda = 0 the ",
        "lower-tail probability is already below alpha_upper; the upper ",
        "noncentrality limit is undefined and reported as NA."
      ),
      "result_qualified", extra_class = "dmar_nc_upper_unavailable"
    )
    upper_ncp <- NA_real_
    achieved_alpha_upper <- NA_real_
  } else {
    upper_ncp <- suppressWarnings(uniroot(
      function(candidate_ncp) {
        log_tail(candidate_ncp, TRUE, alpha_upper) - log(alpha_upper)
      },
      interval = c(0, bracket_right),
      tol = tol,
      extendInt = "downX",
      ...
    ))[["root"]]
    achieved_alpha_upper <- exp(log_tail(upper_ncp, TRUE, alpha_upper))
  }

  # prob_less and prob_greater report the noncentral chi square probability
  # mass on each side of the observed chisq for the distribution centered
  # at that limit. By construction, prob_greater at the ci_lower equals
  # alpha_lower and prob_less at the ci_upper equals alpha_upper.
  term <- c("ci_lower", "ci_upper")
  value <- c(lower_ncp, upper_ncp)
  prob_less <- c(if (lower_ncp == 0) {
    central_lower_tail
  } else {
    1 - achieved_alpha_lower
  }, achieved_alpha_upper)
  prob_greater <- c(
    achieved_alpha_lower,
    if (isTRUE(upper_ncp == 0)) {
      central_upper_tail
    } else {
      1 - achieved_alpha_upper
    }
  )

  out <- if (verbose) {
    data.frame(term, value, prob_less, prob_greater)
  } else {
    data.frame(term, value)
  }
  .nc_limits_result(out, conf_level, alpha_lower, alpha_upper,
    distribution = "chi square", statistic = chisq,
    df = df
  )
}
