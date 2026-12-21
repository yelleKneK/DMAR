# Variance of Cohen's d (exact noncentral t and Hedges-Olkin approximation).
#' Variance of the Standardized Mean Difference (Cohen's \emph{d}) and Hedges'
#' \emph{g}
#'
#' Computes the variance of the sample standardized mean difference
#' (Cohen's \emph{d}) of two independent groups whose scores are normally
#' distributed with a common variance, using the \emph{exact} noncentral
#' \emph{t} sampling distribution (Hedges, 1981) as the default and
#' reporting the large-sample Hedges--Olkin (1985) approximation alongside
#' for comparison. Optionally returns the variance of Hedges' \emph{g},
#' the bias-corrected counterpart of \emph{d}.
#'
#' The exact variance and the large-sample approximation differ in finite
#' samples, and the approximation is the smaller of the two. With
#' \code{true_smd} (\eqn{\delta}) equal to 0 the approximation is the
#' exact variance times \eqn{(\mathit{df} - 2)/\mathit{df}}, where
#' \eqn{\mathit{df} = n_1 + n_2 - 2}: .75 with 5 per group and .97 with
#' 30 per group. The ratio falls as \eqn{|\delta|} grows (.72 and .96 at
#' \eqn{|\delta| = 1}). The variance of Hedges' \emph{g} is the
#' variance of \emph{d} times \eqn{J(\mathit{df})^2}, the square of the
#' bias-correction factor, which is below 1 (.81 with 5 per group, .96
#' with 20 per group) and approaches 1 as the degrees of freedom grow, so the
#' variances of \emph{d} and \emph{g} are different quantities in small
#' samples. Which variance is used matters when it enters meta-analytic
#' weighting, AIPE planning, or a Wald-style standard error.
#'
#' @param true_smd Population standardized mean difference, \eqn{\delta}
#'   in the formulas, at which the variance is evaluated. Numeric scalar or
#'   vector.
#' @param n_1 Sample size in group 1. Scalar or vector.
#' @param n_2 Sample size in group 2. Scalar or vector. Defaults to
#'   \code{n_1} (balanced design).
#' @param unbiased Logical. If \code{TRUE}, returns the variance of
#'   Hedges' \emph{g} (the bias-corrected estimator); if \code{FALSE}
#'   (the default), returns the variance of Cohen's \emph{d}.
#'
#' @return A \code{data.frame} with rows for the exact (noncentral-
#'   \emph{t}) variance and the Hedges--Olkin large-sample approximation.
#'   Columns are \code{term} (\code{"var_smd_exact"} or
#'   \code{"var_smd_approx"}) and \code{value}.
#'
#' @template fitted_table_value
#' @details
#' \strong{Exact noncentral \emph{t} form.} For
#' \eqn{\hat d = (\bar Y_1 - \bar Y_2)/s_p} with pooled \eqn{s_p}, the
#' rescaled statistic \eqn{t = \hat d \sqrt{n_1 n_2 / (n_1 + n_2)}}
#' follows a noncentral \emph{t} with \eqn{\mathit{df} = n_1 + n_2 - 2}
#' degrees of freedom and noncentrality parameter
#' \eqn{\lambda = \delta \sqrt{n_1 n_2 / (n_1 + n_2)}}. The variance of a
#' noncentral \emph{t} is (Johnson, Kotz, & Balakrishnan, 1995, Sec.\ 31.3)
#' \deqn{\mathrm{Var}(t) \;=\;
#'   \frac{\mathit{df}\,(1 + \lambda^2)}{\mathit{df} - 2} \,-\,
#'   \lambda^2 \, c(\mathit{df})^{2},}
#' where \eqn{c(\mathit{df}) = \sqrt{\mathit{df}/2}\,
#' \Gamma((\mathit{df}-1)/2)\,/\,\Gamma(\mathit{df}/2)}; dividing by the
#' design factor \eqn{n_1 n_2 / (n_1 + n_2)} returns \eqn{\mathrm{Var}(\hat d)}.
#' For Hedges' \emph{g}, multiply the result by \eqn{J(\mathit{df})^2}
#' where \eqn{J(\mathit{df}) = 1/c(\mathit{df})} is the Hedges--Olkin
#' (1985) bias-correction factor (see \code{\link{expected_smd}}).
#'
#' \strong{Hedges--Olkin large-sample approximation.} The large-sample
#' approximation (Hedges & Olkin, 1985, equation 8) is
#' \deqn{\mathrm{Var}(\hat d) \;\approx\;
#'   \frac{n_1 + n_2}{n_1 n_2} \;+\;
#'   \frac{\delta^2}{2(n_1 + n_2 - 2)}.}
#' This approaches the exact form only as the degrees of freedom grow:
#' even at \eqn{\delta = 0} it returns \eqn{1/(n_1 n_2 / (n_1 + n_2))}
#' while the exact noncentral \emph{t} variance is
#' \eqn{[\mathit{df}/(\mathit{df} - 2)]/(n_1 n_2 / (n_1 + n_2))}, so the
#' approximation is biased downward by a factor of
#' \eqn{(\mathit{df} - 2)/\mathit{df}}, and the downward bias grows as
#' \eqn{|\delta|} grows and as \eqn{n} shrinks.
#'
#' \strong{Companions.} \code{var_smd()} is the variance partner of
#' \code{\link{expected_smd}} (mean) and \code{\link{ci_smd}} (CI). For
#' design-stage AIPE planning that solves for \eqn{n} given a target CI
#' width on \emph{d}, see \code{\link{ss_aipe_smd}}.
#'
#' @references
#' Hedges, L. V. (1981). Distribution theory for Glass's estimator of
#'   effect size and related estimators. \emph{Journal of Educational
#'   Statistics, 6}(2), 107--128.
#'
#' Hedges, L. V., & Olkin, I. (1985). \emph{Statistical methods for
#'   meta-analysis}. Academic Press.
#'
#' Johnson, N. L., Kotz, S., & Balakrishnan, N. (1995).
#'   \emph{Continuous univariate distributions, volume 2} (2nd ed.).
#'   Wiley.
#'
#' Kelley, K., & Rausch, J. R. (2006). Sample size planning for the
#'   standardized mean difference: Accuracy in parameter estimation via
#'   narrow confidence intervals. \emph{Psychological Methods, 11}(4),
#'   363--385. \doi{10.1037/1082-989X.11.4.363}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge. (See Chapter 4 on individual comparisons and
#'   Chapter 3 on one-way ANOVA.)
#'
#' @seealso \code{\link{smd}}, \code{\link{ci_smd}},
#'   \code{\link{expected_smd}}, \code{\link{ss_aipe_smd}}
#'
#' @examples
#' # 1. Balanced design, true_smd = 0.5, n = 20 per group.
#' var_smd(true_smd = 0.5, n_1 = 20)
#'
#' # 2. Hedges--Olkin approximation drifts from exact when n is small.
#' var_smd(true_smd = 0.5, n_1 = 5)
#' var_smd(true_smd = 0.5, n_1 = 50)
#'
#' # 3. Variance of Hedges' g (bias-corrected).
#' var_smd(true_smd = 0.5, n_1 = 20, unbiased = TRUE)
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @keywords htest
#'
#' @family variance utilities
#'
#' @export

var_smd <- function(true_smd, n_1, n_2 = NULL, unbiased = FALSE) {
  if (!is.numeric(true_smd)) {
    .dmar_refuse_argument(
      "'true_smd' must be numeric.",
      arg = "true_smd"
    )
  }
  if (!is.numeric(n_1)) {
    .dmar_refuse_argument(
      "'n_1' must be numeric.",
      arg = "n_1"
    )
  }
  if (is.null(n_2)) n_2 <- n_1
  if (!is.numeric(n_2)) {
    .dmar_refuse_argument(
      "'n_2' must be numeric.",
      arg = "n_2"
    )
  }

  df_v <- n_1 + n_2 - 2L
  if (any(df_v < 3, na.rm = TRUE)) {
    .dmar_refuse_argument(
      "'n_1 + n_2 - 2' must be >= 3 for var_smd().",
      arg = NULL
    )
  }

  design <- as.numeric(n_1)*n_2/(n_1 + n_2)
  lambda <- true_smd*sqrt(design)

  # Hedges J(df) from its logarithm (R/c4_internals.R).
  log_J <- .hedges_log_J(df_v)
  J <- exp(log_J)

  # Exact noncentral t variance, df (1 + lambda^2) / (df - 2) -
  # lambda^2 / J^2, written so that the two terms in lambda^2, which
  # agree to about 1 / df, are not subtracted from each other:
  #   df / (df - 2) + lambda^2 {2 / (df - 2) - (1 / J^2 - 1)},
  # with 1 / J^2 - 1 = expm1(-2 log J). The remaining difference loses
  # about one digit (2 / (df - 2) against about 3 / (2 df)).
  var_nc_t <- df_v/(df_v - 2) +
    (lambda^2)*(2/(df_v - 2) - expm1((-2)*log_J))
  var_d <- var_nc_t/design

  if (unbiased) var_d <- var_d*(J^2)

  # Hedges-Olkin large-sample approximation:
  var_approx <- (n_1 + n_2)/(as.numeric(n_1)*n_2) + (true_smd^2)/(2*(df_v))
  if (unbiased) var_approx <- var_approx*(J^2)

  out <- data.frame(
    term = c("var_smd_exact", "var_smd_approx"),
    value = c(var_d, var_approx),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  .as_dmar_tbl(out)
}
