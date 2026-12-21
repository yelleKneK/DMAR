# --- Internal integrand for the TOST power calculation -------------------
# Numerical integration via stats::integrate() requires a function that takes
# a numeric vector and returns a numeric vector of the same length. The
# tidy/data-frame-returning public helper (power_density_equivalence_md())
# would not satisfy that contract, so we expose this private numeric version
# for the integrator and re-use it inside the public density function.
.power_equivalence_integrand <- function(sd_values, alpha_level, lower_bound,
                                         upper_bound, true_effect, true_sd,
                                         n_per_treatment, df_error) {
  power_t <- stats::qt(alpha_level, df = df_error, lower.tail = FALSE)
  a <- true_sd/sqrt(df_error) # Chi-distribution scale constant
  # lgamma, not log(gamma(.)): gamma(df_error / 2) overflows to Inf for
  # df_error beyond about 344 (ordinary residual df), which would drive
  # power_const to -Inf and the integrand, and hence the power, silently to 0.
  power_const <- (-(df_error/2 - 1))*log(2) - lgamma(df_error/2) - log(a)
  half_width <- power_t*sqrt(2/n_per_treatment)
  one_over_se <- 1/(true_sd*sqrt(2/n_per_treatment))

  d1 <- (sd_values*half_width + (lower_bound - true_effect))*one_over_se
  d2 <- ((-sd_values)*half_width + (upper_bound - true_effect))*one_over_se
  phi <- stats::pnorm(d2) - stats::pnorm(d1)

  phi*exp(power_const + (df_error - 1)*log(sd_values/a) -
            0.5*((sd_values/a)^2))
}


# --- Shared scale-free quadrature for the TOST power ----------------------
# Consumed by power_equivalence_md() and, for the contrast generalization, by
# .power_equivalence_c_fast() in power_equivalence_c.R. Both reduce to the
# same one-dimensional problem once the equivalence limits are expressed in
# standard error units.
#
# Write r = S / true_sd for the realized error standard deviation on a unit-free
# scale, t for the one-sided critical value, and z_lower, z_upper for the
# equivalence limits measured in standard errors from the true difference.
# Conditional on r, the (1 - 2 * alpha_level) confidence interval falls inside
# the equivalence interval with probability phi(r) = Phi(z_upper - r * t) -
# Phi(z_lower + r * t), which reaches zero at
# r_max = (z_upper - z_lower) / (2 * t), the point where
# the interval is exactly as wide as the equivalence interval, and is zero
# beyond it. The power is the expectation of phi(r) over
# r = sqrt(X / df_error) with X a chi square variate on df_error degrees of
# freedom, so the density of r is
# 2 * df_error * r * dchisq(df_error * r^2, df_error).
#
# Two properties of this form matter. First, every quantity is a ratio, so the
# result cannot depend on the units of the response. Second, the integration
# runs over the extreme quantiles of the distribution of r rather than over
# the raw interval (0, r_max]. That second point is what makes the quadrature
# trustworthy: for a precise design r_max sits far out in the right tail, and
# (0, r_max] can be hundreds of times wider than the region where r has any
# mass at all. The initial Gauss-Kronrod nodes then all land where the density
# has underflowed, and QUADPACK returns message "OK" with a negligible error
# estimate on an essentially zero integral, which reported a power of about
# 1e-13 for designs whose true power is 1. Cutting the domain at the quantiles
# of r instead bounds its width by the spread of r itself (about 18 standard
# deviations of r once df_error is large), so the nodes always sample the mass,
# and
# the discarded tails carry at most 2e-18 of probability.
.power_equivalence_tost_quad <- function(power_t, z_lower, z_upper, df_error) {
  r_max <- (z_upper - z_lower)/(2*power_t)
  if (!is.finite(r_max) || r_max <= 0) {
    return(0)
  }

  tail_p <- 1e-18
  lower <- sqrt(stats::qchisq(tail_p, df = df_error)/df_error)
  upper <- sqrt(stats::qchisq(tail_p, df = df_error, lower.tail = FALSE)/
                  df_error)
  if (r_max <= lower) {
    # The interval can fit only for an error standard deviation smaller than
    # essentially any that will be observed: the power is below 1e-18, and the
    # whole of it lives in the left tail.
    lower <- 0
    upper <- r_max
  } else {
    upper <- min(upper, r_max)
  }
  if (!(upper > lower)) {
    return(0)
  }

  integrand <- function(r) {
    # pmax() at zero: past r_max the two normal tails cross and their
    # difference turns negative, whereas the conditional probability of the
    # interval fitting is exactly zero there.
    pmax(stats::pnorm(z_upper - r*power_t) -
           stats::pnorm(z_lower + r*power_t), 0)*
      2*df_error*r*stats::dchisq(df_error*(r^2), df = df_error)
  }

  power <- stats::integrate(
    integrand,
    lower         = lower, upper = upper,
    subdivisions  = 10000L,
    rel.tol       = 1e-12,
    abs.tol       = 1e-14,
    stop.on.error = TRUE
  )[["value"]]

  # A quadrature result is not automatically a probability. The documented
  # return is a power in [0, 1] and the raw value can land a few units in the
  # last place outside it (values such as 1.000000000013 were reachable), so
  # the interval is enforced rather than assumed.
  min(max(power, 0), 1)
}


#' Power of the Two One-Sided Tests Procedure (TOST) for Equivalence
#'
#' Computes the power of the Schuirmann (1987) two one-sided tests procedure
#' , the probability that a \eqn{(1 - 2\alpha)} confidence interval for the
#' mean difference (or ratio, on the log scale) lies entirely within the
#' equivalence interval \eqn{[\theta_1, \theta_2]} (\code{lower_bound} and
#' \code{upper_bound}), by numerical integration over the chi distribution
#' of the sample standard deviation.
#'
#' @param alpha_level Type I error rate for each of the two one-sided tests
#'   (typically \code{0.05}). The full equivalence test uses a
#'   \eqn{(1 - 2\alpha)} confidence interval.
#' @param logscale Logical. If \code{TRUE}, treatment means are compared on
#'   the logarithmic scale; \code{lower_bound}, \code{upper_bound}, and
#'   \code{true_effect} are then given as ratios of test to reference on the
#'   original scale (untransformed) and are log-transformed internally. If
#'   \code{FALSE}, they are differences of the means.
#' @param lower_bound Lower limit of the equivalence interval on the
#'   original scale: a ratio when \code{logscale = TRUE} (logged
#'   internally), a difference otherwise.
#' @param upper_bound Upper limit of the equivalence interval on the
#'   original scale: a ratio when \code{logscale = TRUE} (logged
#'   internally), a difference otherwise.
#' @param true_effect The true (population) effect: the ratio of the
#'   treatment means on the original scale when \code{logscale = TRUE}
#'   (logged internally), the difference in treatment means otherwise.
#' @param true_sd \eqn{\sqrt{\mathrm{error\ variance}}}; root-MSE from an
#'   ANOVA. On the log scale, this is the coefficient of variation.
#' @param n_per_treatment Number of subjects who receive each treatment:
#'   the size of each group in a parallel design, and the number of
#'   subjects in a crossover design, where every subject receives both
#'   treatments. It is the same quantity in both designs, the \eqn{n} of
#'   the standard error \eqn{\sigma \sqrt{2 / n}} of the estimated
#'   difference, so in a parallel design it is the size of one group and
#'   never the total. Must be greater than 1.
#' @param df_error Error degrees of freedom associated with \code{true_sd}.
#'
#' @return A one-row \code{data.frame} with columns \code{term} (\code{"power"})
#'   and \code{value} (the computed power, in \eqn{[0, 1]}).
#'
#' @template fitted_table_value
#' @details
#' The computation conditions on the error standard deviation the study will
#' actually observe. Given that value, whether the confidence interval fits
#' inside the equivalence interval is an ordinary normal probability, and the
#' power is that probability averaged over the chi distribution the error
#' standard deviation follows on \code{df_error} degrees of freedom. The
#' averaging is carried out on a unit-free scale, with the equivalence limits
#' expressed in standard errors and the error standard deviation as a
#' multiple of \code{true_sd}, so the power depends on the design rather than
#' on the units of the response: with \code{logscale = FALSE}, multiplying
#' \code{lower_bound}, \code{upper_bound}, \code{true_effect}, and
#' \code{true_sd} by a common factor leaves the answer unchanged.
#'
#' \strong{The scale of the bounds and the true effect.} This function and
#' \code{\link{power_equivalence_md_plot}} take \code{lower_bound},
#' \code{upper_bound}, and \code{true_effect} on the original scale: ratios
#' of test to reference with \code{logscale = TRUE}, which are logged
#' before the computation, and differences with \code{logscale = FALSE},
#' which are used as given. \code{\link{power_density_equivalence_md}} takes
#' them on the analysis scale and transforms nothing, so
#' \code{power_equivalence_md(logscale = TRUE, lower_bound = .8, ...)}
#' corresponds to \code{power_density_equivalence_md(lower_bound = log(.8),
#' ...)}.
#'
#' For Phillips's (1990) original example (regular-scale two-period crossover
#' with \eqn{\theta_1 = -0.2}, \eqn{\theta_2 = 0.2}, CV \eqn{= 0.20},
#' \eqn{\delta = 0.05}, \eqn{n = 24}, \eqn{\nu = 22}, which are
#' \code{lower_bound}, \code{upper_bound}, \code{true_sd},
#' \code{true_effect}, \code{n_per_treatment}, and \code{df_error}), this
#' function reproduces the published value of \eqn{0.8029678} (Phillips,
#' 1990, Table 1, 5th row, 5th column).
#'
#' @references
#' Diletti, E., Hauschke, D., & Steinijans, V. W. (1991). Sample size
#'   determination of bioequivalence assessment by means of confidence
#'   intervals. \emph{International Journal of Clinical Pharmacology, Therapy
#'   and Toxicology, 29}(1), 1--8.
#'
#' Kelley, K. (2007a). Confidence intervals for standardized effect
#'   sizes: Theory, application, and implementation. \emph{Journal of
#'   Statistical Software, 20}(8), 1--24. \doi{10.18637/jss.v020.i08}
#'
#' Kelley, K. (2007b). Methods for the behavioral, educational, and
#'   social sciences: An R package. \emph{Behavior Research Methods,
#'   39}(4), 979--984. \doi{10.3758/BF03192993}
#'
#' Phillips, K. F. (1990). Power of the two one-sided tests procedure in
#'   bioequivalence. \emph{Journal of Pharmacokinetics and Biopharmaceutics,
#'   18}(2), 137--144. \doi{10.1007/BF01063556}
#'
#' Schuirmann, D. J. (1987). A comparison of the two one-sided tests
#'   procedure and the power approach for assessing the equivalence of
#'   average bioavailability. \emph{Journal of Pharmacokinetics and
#'   Biopharmaceutics, 15}(6), 657--680.
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @note See the legacy \code{MBESS} package (Kelley, 2007a, 2007b) for
#'   additional details and discussion.
#'
#' @seealso \code{\link{power_equivalence_md_plot}},
#'   \code{\link{power_density_equivalence_md}}
#'
#' @examples
#' # Table 1 of Phillips, 1990, fifth row and fifth column, where the
#' # published power is 0.8029678.
#' power_equivalence_md(
#'   alpha_level = 0.05, logscale = FALSE,
#'   lower_bound = -0.2, upper_bound = 0.2,
#'   true_effect = 0.05, true_sd = 0.20,
#'   n_per_treatment = 24, df_error = 22
#' )
#'
#' # Table 1 of Diletti et al., 1991, on the log scale, so the limits and
#' # the true difference are ratios of test to reference. The published
#' # power is 0.7922796.
#' power_equivalence_md(
#'   alpha_level = 0.05, logscale = TRUE,
#'   lower_bound = 0.8, upper_bound = 1.25,
#'   true_effect = 1.05, true_sd = 0.20,
#'   n_per_treatment = 18, df_error = 16
#' )
#'
#' @keywords design
#'
#' @family equivalence testing
#'
#' @export
#' @import stats
power_equivalence_md <- function(alpha_level, logscale, lower_bound,
                                 upper_bound, true_effect, true_sd,
                                 n_per_treatment, df_error) {
  if (!missing(alpha_level)) .dmar_check_alpha_level(alpha_level)
  .dmar_check_numbers("power_equivalence_md", c(
    "lower_bound", "upper_bound",
    "true_sd", "n_per_treatment", "df_error"
  ), required = c(
    "lower_bound",
    "upper_bound", "true_sd", "n_per_treatment", "df_error"
  ))

  if (!is.numeric(alpha_level) || length(alpha_level) != 1L || alpha_level <=
        0 || alpha_level >= 0.5) {
    .dmar_refuse_argument(
      "'alpha_level' must be a single number in (0, 0.5).",
      arg = "alpha_level"
    )
  }
  if (!is.logical(logscale) || length(logscale) != 1L) {
    .dmar_refuse_argument(
      "'logscale' must be a single logical value.",
      arg = "logscale"
    )
  }
  if (true_sd <= 0) {
    .dmar_refuse_argument(
      "'true_sd' must be positive.",
      arg = "true_sd"
    )
  }
  if (n_per_treatment <= 1) {
    .dmar_refuse_argument(
      "'n_per_treatment' must be greater than 1.",
      arg = "n_per_treatment"
    )
  }
  if (df_error <= 0) {
    .dmar_refuse_argument(
      "'df_error' must be positive.",
      arg = "df_error"
    )
  }
  if (upper_bound <= lower_bound) {
    .dmar_refuse_argument(
      "'upper_bound' must be greater than 'lower_bound'.",
      arg = c("upper_bound", "lower_bound")
    )
  }

  # theta1, theta2, and diff are the bounds and the true effect on the
  # analysis scale: the logarithms of the ratios given when logscale = TRUE,
  # the differences given otherwise.
  if (logscale) {
    if (lower_bound <= 0 || upper_bound <= 0 || true_effect <= 0) {
      .dmar_refuse_argument(
        base::c(
          "On the log scale, 'lower_bound', 'upper_bound', and 'true_",
          "effect' must all be positive."
        ),
        arg = c("lower_bound", "upper_bound", "true_effect")
      )
    }
    theta1 <- log(lower_bound)
    theta2 <- log(upper_bound)
    diff <- log(true_effect)
  } else {
    theta1 <- lower_bound
    theta2 <- upper_bound
    diff <- true_effect
  }

  # The power depends on the response scale only through the two equivalence
  # limits measured in standard errors from the true difference, so the
  # integration is carried out on that unit-free scale. See
  # .power_equivalence_tost_quad() above for the integrand and for why the
  # limits of integration are quantiles of the sampling distribution of the
  # error standard deviation rather than the raw interval it must fall in.
  power_t <- stats::qt(alpha_level, df = df_error, lower.tail = FALSE)
  one_over_se <- 1/(true_sd*sqrt(2/n_per_treatment))

  power <- .power_equivalence_tost_quad(
    power_t = power_t,
    z_lower = (theta1 - diff)*one_over_se,
    z_upper = (theta2 - diff)*one_over_se,
    df_error = df_error
  )

  .as_dmar_tbl(data.frame(
    term = "power", value = power, stringsAsFactors =
      FALSE
  ))
}
