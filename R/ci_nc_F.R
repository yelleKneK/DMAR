#' Confidence Interval for the Noncentrality Parameter of a Noncentral \emph{F}
#' Distribution
#'
#' Finds the noncentrality parameters of a noncentral \emph{F}-distribution
#' that bracket an observed \emph{F}-value with the requested tail
#' probabilities, giving a confidence interval on the population noncentrality
#' parameter. Together with \code{\link{ci_nc_t}} and
#' \code{\link{ci_nc_chisq}}, this is one of the low-level
#' noncentral distribution workhorses on which the \code{ci_*} confidence
#' interval functions (e.g., \code{\link{ci_pvaf}}, \code{\link{ci_snr}},
#' \code{\link{ci_R2}}) are built; most analyses reach it through those
#' functions rather than calling it directly.
#' The function corresponds to \code{conf.limits.ncf()} in MBESS; its name
#' places it in the \code{ci_*} family because a confidence interval is what
#' it computes.
#'
#' @param F_value The observed \emph{F}-value
#' @param conf_level Nominal confidence level (default \code{0.95}) for a
#'   symmetric interval.
#'   A numeric level must be greater than 0 and less than 1.
#' @param df_1 The numerator degrees of freedom
#' @param df_2 The denominator degrees of freedom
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
#' noncentral \emph{F}-distribution with \code{df_1} and \code{df_2} degrees of
#' freedom whose appropriate tail at the observed \code{F_value} contains the
#' requested probability:
#' \itemize{
#'   \item the lower limit satisfies \eqn{P(F \ge \mathtt{F\_value}) =
#'   \mathtt{alpha\_lower}};
#'   \item the upper limit satisfies \eqn{P(F \le \mathtt{F\_value}) =
#'   \mathtt{alpha\_upper}}.
#' }
#' The two conditions run in opposite directions in \eqn{\lambda}: the
#' lower-tail probability \eqn{P(F \le \mathtt{F\_value})} is continuous and
#' strictly decreasing in the noncentrality parameter, so the upper-tail
#' probability \eqn{P(F \ge \mathtt{F\_value})} is continuous and strictly
#' increasing in it. The lower limit is the \eqn{\lambda} at which the upper
#' tail has grown to \code{alpha_lower}, and the upper limit is the
#' \eqn{\lambda} at which the lower tail has shrunk to \code{alpha_upper}.
#' Each is therefore the unique non-negative root of a one-dimensional
#' equation. The root search compares log probabilities in the requested
#' tail and widens its bracket as needed. For tail areas below 0.0001 or
#' noncentrality above 100000 it sums the Poisson mixture of central beta
#' probabilities, with an omitted Poisson mass of
#' at most twice the requested tail area times \eqn{10^{-14}}. A search
#' that would require more than 250001 mixture terms stops with a
#' \code{dmar_computation_failed} condition.
#'
#' Because the noncentrality parameter is bounded below by zero, the lower limit
#' is set to zero whenever the observed \code{F_value} is smaller than the
#' \code{alpha_lower} critical value of the central \emph{F}-distribution (i.e.,
#' the data is consistent with \eqn{\lambda = 0} at the requested confidence
#' level). A warning is issued in that case, and the achieved probabilities
#' reported in the output reflect the actual values at \eqn{\lambda = 0} rather
#' than the requested \code{alpha_lower}. The warning carries the condition
#' class \code{dmar_nc_F_clamp}, so a caller that inverts the noncentral
#' \emph{F} repeatedly can muffle or deduplicate it by class.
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
#' \code{alpha_upper = 0}; \code{NA} on the \code{ci_upper} row when the
#' observed \code{F_value} is so small that even at \eqn{\lambda = 0} the
#' lower-tail probability is already below \code{alpha_upper}, leaving the upper
#' noncentrality limit undefined (a warning is issued).}
#' \item{prob_less}{(\code{verbose = TRUE}) The probability \eqn{P(F \le
#' \mathtt{F\_value})} that an \emph{F}-statistic from the noncentral
#' \emph{F}-distribution centered at the row's limit falls at or below the
#' observed \code{F_value}.}
#' \item{prob_greater}{(\code{verbose = TRUE}) The complementary probability
#' \eqn{P(F \ge \mathtt{F\_value})}. For a positive finite lower limit this
#' equals \code{alpha_lower} on the \code{ci_lower} row. At a zero limit both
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
#' \code{\link{ss_aipe_R2}}, \code{\link{ci_R2}}, \code{\link{ci_nc_t}},
#' \code{\link{ci_nc_chisq}}, \code{\link[stats:FDist]{stats::pf()}},
#' \code{\link[stats:FDist]{stats::qf()}}, \code{\link[stats]{uniroot}}
#'
#' @examples
#' ci_nc_F(F_value = 5, conf_level = 0.95, df_1 = 5, df_2 = 100)
#'
#' # A one-sided (upper) confidence interval.
#' ci_nc_F(
#'   F_value = 5, conf_level = NULL, df_1 = 5, df_2 = 100,
#'   alpha_lower = 0, alpha_upper = 0.05
#' )
#'
#' @keywords design multivariate regression
#'
#' @family noncentral distribution confidence intervals
#'
#' @export
#' @importFrom stats pf uniroot

ci_nc_F <- function(F_value = NULL, conf_level = 0.95, df_1 = NULL, df_2 = NULL,
                    alpha_lower = NULL, alpha_upper = NULL, tol = 1e-9,
                    verbose = TRUE, ...) {
  .dmar_check_spellings(sys.call(), ...names(), names(formals(sys.function())))
  limits <- .ci_nc_F_values(
    F_value, conf_level, df_1, df_2, alpha_lower,
    alpha_upper, tol, verbose, ...
  )
  .nc_limits_result(limits[["table"]], conf_level, limits[["alpha_lower"]],
    limits[["alpha_upper"]],
    distribution = "F",
    statistic = F_value, df = c(df_1, df_2)
  )
}

# Iterative planners and transformed intervals share the full inversion,
# including its validation, boundary warnings, and solver diagnostics.
.ci_nc_F_values <- function(F_value = NULL, conf_level = 0.95,
                            df_1 = NULL, df_2 = NULL, alpha_lower = NULL,
                            alpha_upper = NULL, tol = 1e-9, verbose = TRUE,
                            ...) {
  .dmar_check_flag(verbose, "verbose")
  .dmar_check_conf_level(conf_level, null_ok = TRUE)
  .dmar_check_ncp_options(alpha_lower, alpha_upper, tol)
  .dmar_check_numbers("ci_nc_F", c("F_value", "df_1", "df_2"))
  if (is.null(F_value)) {
    .dmar_refuse_argument(
      "You must specify 'F_value'.",
      arg = "F_value"
    )
  }
  if (F_value < 0) {
    .dmar_refuse_argument(
      "'F_value' must be non-negative.",
      arg = "F_value"
    )
  }
  if (is.null(df_1) || is.null(df_2)) {
    .dmar_refuse_argument(
      base::c(
        "You must specify both numerator and denominator degrees of ",
        "freedom ('df_1' and 'df_2')."
      ),
      arg = c("df_1", "df_2")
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

  # The mean of a noncentral F is roughly (df_1 + lambda) / df_1 * df_2 / (df_2
  # - 2).
  # An initial right bracket scaled by F_value * df_1 puts the root well inside,
  # and uniroot's extendInt widens it if not.
  bracket_right <- max(4*F_value*df_1, 100)

  central_lower_tail <- stats::pf(F_value, df_1, df_2)
  central_upper_tail <- stats::pf(F_value, df_1, df_2, lower.tail = FALSE)
  log_tail <- function(lambda, lower, target) {
    .dmar_ncf_log_tail(F_value, df_1, df_2, lambda, lower, target)
  }

  if (alpha_lower == 0 || central_upper_tail == alpha_lower) {
    lower_ncp <- 0
    achieved_alpha_lower <- central_upper_tail
  } else if (central_upper_tail > alpha_lower) {
    # F_value is not significant at alpha_lower under H0; no lambda > 0 puts as
    # little as alpha_lower mass beyond F_value, since the noncentral F's
    # upper-tail mass at F_value increases with lambda from its already-too-
    # large value at lambda = 0. This is a normal consequence of a small
    # observed F, not a failure, so it is a warning, not an error. The
    # condition class "dmar_nc_F_clamp" lets the ci_* callers restate the
    # consequence for their own effect size and lets the iterative planners
    # deduplicate the warning by class.
    .dmar_warn(
      base::c(
        "The observed F_value is below the alpha_lower critical value of ",
        "the central F-distribution, so the lower confidence limit on ",
        "the noncentrality parameter is 0."
      ),
      "nc_F_clamp", extra_class = "dmar_nc_lower_boundary"
    )
    lower_ncp <- 0
    achieved_alpha_lower <- central_upper_tail
  } else {
    lower_ncp <- tryCatch(
      suppressWarnings(uniroot(
        function(candidate_ncp) {
          log_tail(candidate_ncp, FALSE, alpha_lower) - log(alpha_lower)
        },
        interval = c(0, bracket_right),
        tol = tol,
        extendInt = "upX",
        ...
      ))[["root"]],
      error = function(e) {
        if (inherits(e, "dmar_refusal") &&
              !inherits(e, "dmar_computation_failed")) {
          stop(e)
        }
        .dmar_refuse(
          sprintf(
            base::paste0(
              "In ci_nc_F(), the root search for the lower noncentrality ",
              "limit failed for F_value = %s with df_1 = %s and df_2 = ",
              "%s (alpha_lower = %s). The inner solver reported: %s. ",
              "Verify that 'F_value' and the degrees of freedom describe ",
              "the intended analysis; if they do, adjust 'tol' or ",
              "request one-sided limits through 'alpha_lower' and 'alpha_",
              "upper'."
            ),
            format(F_value), format(df_1), format(df_2), format(alpha_lower),
            conditionMessage(e)
          ), "computation_failed"
        )
      }
    )
    achieved_alpha_lower <- exp(log_tail(lower_ncp, FALSE, alpha_lower))
  }

  if (alpha_upper == 0) {
    upper_ncp <- Inf
    achieved_alpha_upper <- 0
  } else if (central_lower_tail == alpha_upper) {
    upper_ncp <- 0
    achieved_alpha_upper <- central_lower_tail
  } else if (central_lower_tail < alpha_upper) {
    .dmar_warn(
      base::c(
        "The observed F_value is so small that even at lambda = 0 the ",
        "lower-tail probability is already below alpha_upper; the upper ",
        "noncentrality limit is undefined and reported as NA."
      ),
      "result_qualified", extra_class = "dmar_nc_upper_unavailable"
    )
    upper_ncp <- NA_real_
    achieved_alpha_upper <- NA_real_
  } else {
    upper_ncp <- tryCatch(
      suppressWarnings(uniroot(
        function(candidate_ncp) {
          log_tail(candidate_ncp, TRUE, alpha_upper) - log(alpha_upper)
        },
        interval = c(0, bracket_right),
        tol = tol,
        extendInt = "downX",
        ...
      ))[["root"]],
      error = function(e) {
        if (inherits(e, "dmar_refusal") &&
              !inherits(e, "dmar_computation_failed")) {
          stop(e)
        }
        .dmar_refuse(
          sprintf(
            base::paste0(
              "In ci_nc_F(), the root search for the upper noncentrality ",
              "limit failed for F_value = %s with df_1 = %s and df_2 = ",
              "%s (alpha_upper = %s). The inner solver reported: %s. ",
              "Verify that 'F_value' and the degrees of freedom describe ",
              "the intended analysis; if they do, adjust 'tol' or ",
              "request one-sided limits through 'alpha_lower' and 'alpha_",
              "upper'."
            ),
            format(F_value), format(df_1), format(df_2), format(alpha_upper),
            conditionMessage(e)
          ), "computation_failed"
        )
      }
    )
    achieved_alpha_upper <- exp(log_tail(upper_ncp, TRUE, alpha_upper))
  }

  # prob_less and prob_greater report the noncentral F probability mass on each
  # side of the observed F_value for the distribution centered at that limit.
  # By construction, prob_greater at the ci_lower equals alpha_lower and
  # prob_less at the ci_upper equals alpha_upper.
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
  list(table = out, alpha_lower = alpha_lower, alpha_upper = alpha_upper)
}
