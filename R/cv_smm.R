# Critical value for the Studentized Maximum Modulus (SMM) distribution.

#' Provides the Critical Value of the Studentized Maximum Modulus Distribution
#'
#' @param alpha_level Type I error rate (i.e., the family-wise false-positive
#'   rate).
#' @param df Error degrees of freedom (typically \eqn{N - k} in a one-way
#'   ANOVA).
#'   May be \code{Inf}, in which case the known-variance (normal) limit is used.
#' @param n_comparisons The number of simultaneous comparisons (\eqn{m}) for
#'   which a family-wise critical value is desired.
#' @inheritParams cv_f verbose
#'
#' @return Returns the critical value as a \code{data.frame}, following
#'   the format used by \code{\link{cv_t}}.
#'
#' @template fitted_table_value
#' @details The Studentized maximum modulus (SMM) distribution is the
#'   distribution of \deqn{\max_{i=1,\ldots,m}\, |Z_i| \,/\, S,}
#'   where \eqn{Z_1, \ldots, Z_m} are independent standard normal variates
#'   and \eqn{S} is independent of the \eqn{Z_i} and equal to
#'   \eqn{\sqrt{\chi^2_{df} / df}}.
#'
#'   \strong{What the SMM is used for.} The SMM critical value is the
#'   multiplier that turns a set of \eqn{m} individual estimates into a family
#'   of simultaneous confidence intervals, or equivalently a family of tests,
#'   that jointly control the family-wise error rate at level
#'   \code{alpha_level}.
#'   Because the modulus is the largest of \eqn{m} standardized statistics in
#'   absolute value, requiring that maximum to clear the critical value bounds
#'   the chance of any one of the \eqn{m} intervals failing to cover (or any
#'   one of the \eqn{m} tests producing a false positive). Maxwell, Delaney,
#'   and Kelley (2027, Chapter 5) describe this use in the context of the
#'   multiple-comparisons problem: when a researcher forms several means or
#'   contrasts and wants the stated coverage to hold across the whole set
#'   rather than one interval at a time, the SMM supplies the simultaneous
#'   critical value. A pair-by-pair construction, applied to \eqn{m}
#'   comparisons, is \eqn{\hat\psi_i \pm
#'   c_{\alpha;m,df}\,\mathit{SE}_{\hat\psi_i}}
#'   with \eqn{c_{\alpha;m,df}} the SMM critical value returned here. When
#'   \eqn{m = 1} it reduces to the ordinary two-sided \emph{t} critical value.
#'   \code{\link{ci_dunnett_t3}} uses it, at each pair's Welch--Satterthwaite
#'   degrees of freedom, for all pairwise comparisons of means without
#'   assuming homogeneity of variance (Dunnett's T3).
#'
#'   \strong{How it is computed.} The \eqn{m} statistics are independent given
#'   the common scale estimate \eqn{S}, so the joint distribution factorizes
#'   after conditioning on \eqn{S} and the \eqn{m}-dimensional integral that
#'   defines the maximum modulus collapses to a single one-dimensional integral,
#'   \deqn{P\!\left(\max_i |Z_i|/S \le c\right) =
#'         \int_0^\infty \bigl[\,2\,\Phi(c\,s) - 1\,\bigr]^{m}\, f_S(s)\; ds,}
#'   where \eqn{f_S} is the density of \eqn{S = \sqrt{\chi^2_{df}/df}}. This
#'   package evaluates that integral with \code{\link[stats]{integrate}} and
#'   inverts it with \code{\link[stats]{uniroot}}, so the returned value is
#'   deterministic and accurate to the solver tolerance (there is no Monte
#'   Carlo simulation and no random seed). When \code{df = Inf} the scale is
#'   degenerate at 1 and the closed form
#'   \eqn{c = \Phi^{-1}\!\bigl((1 + (1-\alpha)^{1/m})/2\bigr)} is returned; when
#'   \eqn{m = 1} the value is exactly \eqn{t_{1-\alpha/2,\,df}}.
#'
#'   When \code{df} is small and the critical value large (\code{df} below 1
#'   at conventional levels, for example below about .8 at an
#'   \code{alpha_level} of .05 and below about .6 at .10, or \code{df} of
#'   about 2 or less with an \code{alpha_level} of .02 or less), the
#'   integrand rises from 0 to 1 in a narrow band near \eqn{s = 0} that an
#'   adaptive rule can miss. Every root is therefore checked against the
#'   upper tail computed another way, by conditioning on
#'   \eqn{W = \max_i |Z_i|} instead of on \eqn{S},
#'   \deqn{P\!\left(\max_i |Z_i|/S > c\right) = \int_0^\infty F_S(w/c)\,
#'   g_W(w)\; dw,}
#'   where \eqn{F_S} is the distribution function of \eqn{S} and
#'   \eqn{g_W(w) = 2m\,[2\Phi(w) - 1]^{m-1}\phi(w)} the density of \eqn{W},
#'   and the root is found on that tail instead when the two disagree.
#'
#' @references
#' Stoline, M. R., & Ury, H. K. (1979). Tables of the Studentized
#'   maximum modulus distribution and an application to multiple
#'   comparisons among means. \emph{Technometrics, 21}(1), 87--93.
#'   \doi{10.1080/00401706.1979.10489726}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027).
#'   \emph{Designing experiments and analyzing data: A model comparison
#'   perspective} (4th ed.). Routledge. (See Chapter 5 on the
#'   multiple-comparisons problem, where simultaneous confidence intervals for
#'   several means or contrasts are developed; Appendix Table A.5 reports SMM
#'   critical values.)
#'
#' @examples
#' # Following the simultaneous-intervals setting of Maxwell, Delaney, and
#' # Kelley (2027, Chapter 5): a researcher forms m = 5 comparisons and wants
#' # all five confidence intervals to hold simultaneously at the .05 level,
#' # with 36 error degrees of freedom.
#' cv_smm(alpha_level = 0.05, df = 36, n_comparisons = 5)
#'
#' # When m = 1, the SMM critical value reduces to the two-sided
#' # t critical value:
#' cv_smm(alpha_level = 0.05, df = 36, n_comparisons = 1)$value
#' cv_t(alpha_level = 0.05, df = 36)$value[2] # upper_cv from cv_t
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{ci_dunnett_t3}}, which uses this critical value for
#'   all pairwise comparisons without assuming homogeneity of variance;
#'   \code{\link{cv_t}}, \code{\link{cv_tukey_hsd}},
#'   \code{\link{cv_dunnett}}, \code{\link{cv_scheffe}}
#'
#' @keywords design htest
#'
#' @family critical values
#'
#' @export
#' @import stats
cv_smm <- function(alpha_level, df, n_comparisons, verbose = TRUE) {
  .dmar_check_flag(verbose, "verbose")
  if (!missing(alpha_level)) .dmar_check_alpha_level(alpha_level)
  .dmar_check_numbers("cv_smm", c("df", "n_comparisons"), required = c(
    "df",
    "n_comparisons"
  ))
  if (missing(alpha_level)) {
    .dmar_refuse_argument(
      "You must specify 'alpha_level'.",
      arg = "alpha_level"
    )
  }
  if (missing(df)) {
    .dmar_refuse_argument(
      "You must specify the error degrees of freedom 'df'.",
      arg = "df"
    )
  }
  if (missing(n_comparisons)) {
    .dmar_refuse_argument(
      "You must specify the number of comparisons 'n_comparisons'.",
      arg = "n_comparisons"
    )
  }
  if (alpha_level <= 0 || alpha_level >= 1) {
    .dmar_refuse_argument(
      "'alpha_level' must be in (0, 1).",
      arg = "alpha_level"
    )
  }
  if (df <= 0) {
    .dmar_refuse_argument(
      "'df' must be positive.",
      arg = "df"
    )
  }
  if (n_comparisons < 1 || n_comparisons != round(n_comparisons)) {
    .dmar_refuse_argument(
      "'n_comparisons' must be a positive integer.",
      arg = "n_comparisons"
    )
  }

  value <- .smm_upper_cv(alpha_level, df, n_comparisons)

  area_less <- 1 - alpha_level
  area_greater <- alpha_level

  if (verbose == TRUE) {
    return(.as_dmar_tbl(data.frame(
      term = "upper_cv", value = value,
      area_less = area_less, area_greater = area_greater
    )))
  }
  .as_dmar_tbl(data.frame(term = "upper_cv", value = value))
}
