#' Random Effects Meta-Analysis of Standardized Mean Differences
#'
#' Pools two-group standardized mean differences across independent studies.
#' Each study contributes its standardized mean difference and per-group
#' sample sizes; the function computes the within-study sampling variances,
#' applies the Hedges small-sample bias correction by default (the same
#' \eqn{J} factor as \code{\link{expected_smd}} and \code{\link{smd}}), and
#' fits the random effects model of \code{\link{meta_es}}, returning the
#' pooled effect with its confidence interval, tau and tau-squared with
#' intervals, I-squared, Cochran's Q, and a prediction interval for the
#' effect in a new study.
#'
#' @param smd Numeric vector of standardized mean differences (Cohen's
#'   \emph{d}), one per study, positive in the direction of the common
#'   hypothesis.
#' @param n_1,n_2 Per-group sample sizes for each study.
#' @param unbiased Logical: convert each \emph{d} to Hedges \emph{g} (the
#'   small-sample unbiased estimator) before pooling? Default \code{TRUE}.
#'   Set \code{FALSE} to pool the raw \emph{d} values, for example when
#'   reproducing a historical analysis such as Raudenbush (1984) that
#'   predates routine use of the correction.
#' @param method,hartung_knapp,conf_level Passed to \code{\link{meta_es}}:
#'   the tau-squared estimator (\code{"reml"} default), the Hartung--Knapp
#'   small-sample adjustment (default \code{TRUE}), and the confidence
#'   level. Under the adjustment, identical effect sizes give a zero
#'   adjusted standard error and a warning of class
#'   \code{dmar_meta_hk_zero_se}; see \code{?meta_es}.
#'
#' @details
#' The within-study variance is the standard large-sample form
#' \deqn{v_i = \frac{n_{1i} + n_{2i}}{n_{1i} n_{2i}} +
#'       \frac{g_i^2}{2 (n_{1i} + n_{2i})},}
#' computed from the bias-corrected \eqn{g_i} when \code{unbiased = TRUE}
#' (Hedges, 1981; Borenstein, Hedges, Higgins, & Rothstein, 2009). All
#' reported quantities are in the standardized mean difference metric.
#'
#' @return A \code{data.frame} (class \code{dmar_meta}, a
#'   \code{\link{dmar_tbl}}) with the same
#'   rows and attributes as \code{\link{meta_es}}, the attributes
#'   \code{hartung_knapp_q} and \code{se_conventional} included when the
#'   Hartung--Knapp adjustment is applied. The test statistic is the row
#'   \code{test_statistic}, and the \code{test_distribution} and
#'   \code{test_df} attributes give its reference distribution.
#'
#' @template fitted_table_identity
#' @references
#' Borenstein, M., Hedges, L. V., Higgins, J. P. T., & Rothstein, H. R.
#'   (2009). \emph{Introduction to meta-analysis}. Wiley.
#'
#' Hedges, L. V. (1981). Distribution theory for Glass's estimator of
#'   effect size and related estimators. \emph{Journal of Educational
#'   Statistics, 6}(2), 107--128.
#'
#' Raudenbush, S. W. (1984). Magnitude of teacher expectancy effects on
#'   pupil IQ as a function of the credibility of expectancy induction: A
#'   synthesis of findings from 18 experiments. \emph{Journal of
#'   Educational Psychology, 76}(1), 85--97.
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{meta_es}} for the engine and the reported rows;
#'   \code{\link{smd}} and \code{\link{ci_smd}} for the single-study
#'   quantities; \code{\link{plot_forest}} for the picture;
#'   \code{\link{teacher_expectancy}} for the example data.
#'
#' @family meta-analysis
#'
#' @keywords models
#'
#' @examples
#' # Pool the teacher expectancy studies (Raudenbush, 1984). Hedges g and
#' # the Hartung--Knapp adjustment are on by default; the prediction
#' # interval shows where a new expectancy study would be expected to land.
#' data(teacher_expectancy)
#' meta_smd(
#'   smd = teacher_expectancy$d,
#'   n_1 = teacher_expectancy$n_experimental,
#'   n_2 = teacher_expectancy$n_control
#' )
#'
#' @export
meta_smd <- function(smd, n_1, n_2, unbiased = TRUE,
                     method = c("reml", "pm", "dl", "fe"),
                     hartung_knapp = TRUE, conf_level = 0.95) {
  if (!missing(method)) .dmar_check_method(method, "method")
  method <- match.arg(method)
  k <- length(smd)
  if (!is.numeric(smd) || k < 2L || anyNA(smd)) {
    .dmar_refuse_argument(
      "'smd' must be two or more standardized mean differences.",
      arg = "smd"
    )
  }
  for (nm in c("n_1", "n_2")) {
    val <- get(nm)
    if (!is.numeric(val) || length(val) != k || anyNA(val) || any(val < 2) ||
          any(!is.finite(val)) || any(val != round(val))) {
      .dmar_refuse_argument(c(
        sprintf(
          "'%s' must give an integer sample size (>= 2) for each ",
          nm
        ), "study."
      ), arg = nm)
    }
  }
  if (!is.logical(unbiased) || length(unbiased) != 1L || is.na(unbiased)) {
    .dmar_refuse_argument("'unbiased' must be TRUE or FALSE.", arg = "unbiased")
  }

  N <- as.double(n_1) + n_2
  yi <- smd
  if (unbiased) {
    df <- N - 2
    J <- .hedges_J(df)
    yi <- J*smd
  }
  vi <- N/(as.numeric(n_1)*n_2) + (yi^2)/(2*N)

  meta_es(yi, vi,
    method = method, hartung_knapp = hartung_knapp,
    conf_level = conf_level
  )
}
