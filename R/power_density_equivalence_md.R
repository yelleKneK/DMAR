#' Density Underlying the TOST Power Calculation
#'
#' Evaluates the integrand whose integral over \eqn{(0, \mathrm{upper})}
#' yields the power of the Schuirmann (1987) two one-sided tests procedure;
#' see \code{\link{power_equivalence_md}}. Useful for plotting the integrand
#' and for diagnostic work.
#'
#' \strong{The analysis scale.} Unlike \code{\link{power_equivalence_md}},
#' which takes the bounds and the true effect on the original scale and logs
#' ratios when \code{logscale = TRUE}, this function has no
#' \code{logscale} argument and transforms nothing: \code{lower_bound},
#' \code{upper_bound}, and \code{true_effect} are on the scale of the
#' analysis, differences of the means, or, for means compared on the log
#' scale, logarithms of the ratios (\code{log(0.8)} for a ratio of 0.8).
#'
#' @param sd_values Numeric vector of \eqn{\sigma} values at which to
#'   evaluate the integrand.
#' @param alpha_level Type I error rate for each of the two one-sided tests.
#' @param lower_bound Lower limit of the equivalence interval on the
#'   analysis scale: a difference, or the logarithm of a ratio.
#' @param upper_bound Upper limit of the equivalence interval on the
#'   analysis scale: a difference, or the logarithm of a ratio.
#' @param true_effect The true (population) effect on the analysis scale:
#'   the difference in treatment means, or the logarithm of their ratio.
#' @param true_sd \eqn{\sqrt{\mathrm{error\ variance}}}.
#' @param n_per_treatment Number of subjects who receive each treatment
#'   (the size of each group in a parallel design; every subject in a
#'   crossover design), as in \code{\link{power_equivalence_md}}.
#' @param df_error Error degrees of freedom for \code{true_sd}.
#'
#' @return A \code{data.frame} with one row per supplied
#'   \code{sd_values}, and columns \code{sd_values} and
#'   \code{power_density}.
#'
#' @references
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
#' @seealso \code{\link{power_equivalence_md}},
#'   \code{\link{power_equivalence_md_plot}}
#'
#' @examples
#' # Density at a single value of true_sd:
#' power_density_equivalence_md(
#'   sd_values = 0.10, alpha_level = 0.05,
#'   lower_bound = -0.2, upper_bound = 0.2,
#'   true_effect = 0.05, true_sd = 0.20,
#'   n_per_treatment = 24, df_error = 22
#' )
#'
#' # Vectorized over a grid:
#' grid <- power_density_equivalence_md(
#'   sd_values = seq(0.01, 0.40, length.out = 50),
#'   alpha_level = 0.05, lower_bound = -0.2, upper_bound = 0.2,
#'   true_effect = 0.05, true_sd = 0.20, n_per_treatment = 24, df_error = 22
#' )
#' head(grid)
#'
#' # On the log scale the bounds and the true effect are logarithms of the
#' # ratios: the ratios .8, 1.25, and 1.05 of power_equivalence_md(logscale =
#' # TRUE) are given here as their logarithms.
#' power_density_equivalence_md(
#'   sd_values = 0.10, alpha_level = 0.05,
#'   lower_bound = log(0.8), upper_bound = log(1.25),
#'   true_effect = log(1.05), true_sd = 0.20,
#'   n_per_treatment = 18, df_error = 16
#' )
#'
#' @keywords design
#'
#' @family equivalence testing
#'
#' @export
#' @import stats
power_density_equivalence_md <- function(sd_values, alpha_level, lower_bound,
                                         upper_bound, true_effect, true_sd,
                                         n_per_treatment, df_error) {
  if (!missing(alpha_level)) .dmar_check_alpha_level(alpha_level)
  density <- .power_equivalence_integrand(
    sd_values = sd_values,
    alpha_level = alpha_level, lower_bound = lower_bound,
    upper_bound = upper_bound, true_effect = true_effect, true_sd = true_sd,
    n_per_treatment = n_per_treatment, df_error = df_error
  )
  data.frame(
    sd_values = sd_values, power_density = density,
    stringsAsFactors = FALSE
  )
}
