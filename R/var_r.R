# Asymptotic variance of the Pearson correlation.
#' Asymptotic Variance of the Pearson Correlation Coefficient
#'
#' Computes the large-sample variance of the sample Pearson correlation
#' under bivariate normality and the variance of its Fisher \emph{Z}
#' transform. This standalone function is useful for AIPE planning,
#' meta-analytic weighting, and Wald-style inference on \emph{r}.
#'
#' The variance of \emph{r} is evaluated at the population correlation
#' \code{true_cor} and the sample size \code{N}. Substituting a sample
#' correlation for \code{true_cor} gives a plug-in estimate of that
#' variance, which carries the sampling error of the correlation it was
#' computed from. The variance of the Fisher \emph{Z} transform,
#' \eqn{1/(N - 3)}, depends on \code{N} alone.
#'
#' @param true_cor Population correlation coefficient \eqn{\rho}. Numeric scalar
#'   or
#'   vector in \eqn{(-1, 1)}.
#' @param N Total sample size on which the Pearson \eqn{r} would be
#'   computed. Scalar or vector.
#'
#' @return A \code{data.frame} with the rows
#'   \itemize{
#'     \item \code{var_r_normal}, the normal-theory
#'       asymptotic variance \eqn{(1 - \rho^2)^2 / (N - 1)}
#'       (Hotelling, 1953, Section 7),
#'     \item \code{var_fisher_z}, the variance of the Fisher
#'       \eqn{Z} transform, \eqn{1/(N - 3)}.
#'   }
#'
#' @template fitted_table_value
#' @details
#' \strong{Normal-theory variance (default).} Under bivariate normality
#' the large-sample variance is
#' \deqn{\mathrm{Var}(\hat r) \;\approx\; (1 - \rho^2)^2 / (N - 1),}
#' the leading term of the exact moment expansion (Hotelling, 1953,
#' Section 7; the exact density of \eqn{r} is Fisher's, 1915).
#' As \eqn{N} grows, \eqn{N} times this variance approaches
#' \eqn{(1 - \rho^2)^2}, the variance of the limiting distribution of
#' \eqn{\sqrt{N}(\hat r - \rho)}. Carried to the Fisher \eqn{Z} scale by
#' the delta method it becomes \eqn{1/(N - 1)}; the interval of
#' \code{\link{ci_r}} uses Fisher's \eqn{1/(N - 3)} on that scale instead
#' (see below).
#'
#' \strong{Non-normal margins.} The normal-theory variance does not hold
#' when the margins are not normal: marginal kurtosis can change the
#' large-sample variance of \eqn{r} considerably when \eqn{\rho \ne 0}
#' (Bonett & Wright, 2000, p. 24), and in general the variance depends on
#' every fourth-order cumulant of the joint distribution (Duncan & Layard,
#' 1973, Equation 1.1).
#'
#' \strong{Connection to Fisher's Z transform.} On the variance-
#' stabilized scale \eqn{Z = \tanh^{-1}(r)} the asymptotic variance is
#' \eqn{1/(N-3)} regardless of \eqn{\rho} (Fisher, 1921). This is
#' reported alongside the raw-scale variance because it is the natural
#' working scale for CI construction (\code{\link{ci_r}}).
#'
#' @references
#' Bonett, D. G., & Wright, T. A. (2000). Sample size requirements for
#'   estimating Pearson, Kendall and Spearman correlations.
#'   \emph{Psychometrika, 65}(1), 23--28. \doi{10.1007/BF02294183}
#'
#' Duncan, G. T., & Layard, M. W. J. (1973). A Monte-Carlo study of
#'   asymptotically robust tests for correlation coefficients.
#'   \emph{Biometrika, 60}(3), 551--558. \doi{10.1093/biomet/60.3.551}
#'
#' Fisher, R. A. (1915). Frequency distribution of the values of the
#'   correlation coefficient in samples from an indefinitely large
#'   population. \emph{Biometrika, 10}(4), 507--521.
#'
#' Fisher, R. A. (1921). On the "probable error" of a coefficient of
#'   correlation deduced from a small sample. \emph{Metron, 1}, 3--32.
#'
#' Hotelling, H. (1953). New light on the correlation coefficient and its
#'   transforms. \emph{Journal of the Royal Statistical Society, Series B,
#'   15}(2), 193--232. (Section 7 gives the exact moments of \eqn{r}.)
#'
#' Kelley, K., & Maxwell, S. E. (2003). Sample size for multiple
#'   regression: Obtaining regression coefficients that are accurate,
#'   not simply significant. \emph{Psychological Methods, 8}(3),
#'   305--321. \doi{10.1037/1082-989X.8.3.305}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027).
#'   \emph{Designing experiments and analyzing data: A model comparison
#'   perspective} (4th ed.). Routledge.
#'
#' Olkin, I., & Finn, J. D. (1995). Correlations redux.
#'   \emph{Psychological Bulletin, 118}(1), 155--164.
#'   \doi{10.1037/0033-2909.118.1.155}
#'
#' @seealso \code{\link{expected_r}}, \code{\link{ci_r}},
#'   \code{\link{var_partial_r}}, \code{\link{var_semipartial_r}}
#'
#' @examples
#' # 1. Normal-theory variance:
#' var_r(true_cor = 0.30, N = 50)
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @keywords htest
#'
#' @family variance utilities
#'
#' @export

var_r <- function(true_cor, N) {
  if (!is.numeric(true_cor)) {
    .dmar_refuse_argument(
      "'true_cor' must be numeric.",
      arg = "true_cor"
    )
  }
  if (any(abs(true_cor) >= 1, na.rm = TRUE)) {
    .dmar_refuse_argument(
      "'true_cor' must lie strictly inside (-1, 1).",
      arg = "true_cor"
    )
  }
  if (!is.numeric(N) || any(N < 4, na.rm = TRUE)) {
    .dmar_refuse_argument("'N' must be numeric and >= 4.", arg = "N")
  }

  base <- ((1 - true_cor^2)^2)/(N - 1)
  var_z <- 1/(N - 3)

  rows <- data.frame(
    term = c("var_r_normal", "var_fisher_z"),
    value = c(base, var_z),
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  .as_dmar_tbl(rows)
}
