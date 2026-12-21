#' Random Effects Meta-Analysis of Correlations
#'
#' Pools correlations across independent studies on the Fisher's \emph{Z}
#' scale and reports the results back in the correlation metric. Optionally,
#' each study's correlation is first corrected for attenuation due to
#' measurement error in either or both variables (the Spearman correction of
#' \code{\link{correction_for_attenuation}}, the basic artifact correction of
#' Hunter and Schmidt's psychometric meta-analysis), using reliabilities you
#' supply, for example from the \code{\link{reliability}} family. The
#' pooled quantity is then the correlation between the constructs rather
#' than the attenuated correlation between the observed scores, and the
#' weight of each study comes from the sampling variance of its corrected
#' correlation, which the correction enlarges.
#'
#' @param r Numeric vector of observed correlations, one per study, each in
#'   (-1, 1).
#' @param n Per-study sample sizes (integer, at least 4).
#' @param reliability_x,reliability_y Optional per-study reliabilities in
#'   (0, 1] for the two measured variables; a single value is recycled
#'   across studies. When either is supplied, each correlation is
#'   disattenuated by \eqn{r_i / \sqrt{\rho_{xx,i}\, \rho_{yy,i}}} before
#'   pooling (a reliability left \code{NULL} is treated as 1), and its
#'   sampling variance is that of the corrected correlation (see Details).
#'   By default the reliabilities are treated as known constants.
#' @param sampling_covariance Optional list of one sampling covariance matrix
#'   per independent study, for its observed correlation and two reliability
#'   estimates on their original scales. Give both rows and columns the names
#'   \code{r}, \code{reliability_x}, and \code{reliability_y}. Enter a zero
#'   row and column for a known reliability. Common reliability estimates
#'   shared across studies induce dependence outside this model.
#' @inheritParams meta_es
#' @param method,hartung_knapp Passed to \code{\link{meta_es}}.
#'   Under the Hartung--Knapp adjustment, identical correlations give a zero
#'   adjusted standard error and a warning of class
#'   \code{dmar_meta_hk_zero_se}; see \code{?meta_es}. In that warning the
#'   degenerate limits and the conventional normal interval are in the
#'   correlation metric, as the reported rows are, and the conventional
#'   standard error is on the Fisher's \emph{Z} scale, where the model is
#'   fit, and is labeled so.
#'
#' @details
#' Without reliabilities, pooling uses \eqn{z_i = \mathrm{atanh}(r_i)} with
#' sampling variance \eqn{1 / (n_i - 3)}; with them, the effect sizes and
#' their sampling variances are those given under Corrected correlations
#' below. Either way, the pooled estimate, its confidence limits, and the
#' prediction interval are transformed back through \eqn{\tanh}. The
#' heterogeneity quantities (tau, tau-squared, I-squared, H-squared, Q)
#' remain on the Fisher's \emph{Z} scale, where the model lives; tau is
#' therefore the between-study standard deviation of the Fisher's \emph{Z}
#' values.
#'
#' \strong{Corrected correlations.} With \eqn{a_i = \rho_{xx,i}\,
#' \rho_{yy,i}}, the corrected correlation is
#' \eqn{r_{c,i} = r_i / \sqrt{a_i}} and the effect size pooled is
#' \eqn{\mathrm{atanh}(r_{c,i})}. The correction divides the sampling error
#' of \eqn{r_i} by \eqn{\sqrt{a_i}} along with \eqn{r_i} itself, so a
#' corrected correlation is less precise than the observed correlation it
#' came from, and the Fisher's \emph{Z} transformation, which makes the
#' sampling variance of \eqn{\mathrm{atanh}(r_i)} free of the population
#' correlation, does not do the same for \eqn{\mathrm{atanh}(r_{c,i})}. The
#' sampling variance used is the delta method approximation
#' \deqn{v_i = \frac{(1 - r_i^2)^2}{a_i (1 - r_{c,i}^2)^2 (n_i - 3)},}
#' which is \eqn{1 / (n_i - 3)}, the sampling variance of
#' \eqn{\mathrm{atanh}(r_i)}, times the square of the derivative of
#' \eqn{\mathrm{atanh}(r_{c,i})} with respect to \eqn{\mathrm{atanh}(r_i)}.
#' That derivative exceeds 1 whenever \eqn{a_i < 1}, and it grows without
#' bound as \eqn{r_{c,i}} approaches 1 in magnitude. It is evaluated at each
#' study's observed correlation, so \eqn{v_i} depends on that study alone,
#' as the model of \code{\link{meta_es}} takes the sampling variances to
#' be known. With no correction (\eqn{a_i = 1}), \eqn{v_i} is
#' \eqn{1 / (n_i - 3)} exactly. The \eqn{v_i} enter wherever the sampling
#' variances do: the weights, the pooled estimate with its standard error
#' and confidence interval, the between-study variance with its interval,
#' I-squared, H-squared, Q, and the prediction interval. For five studies
#' with \eqn{r = 0.40}, \eqn{n = 100}, and both reliabilities 0.80, each
#' corrected correlation is 0.50 and each \eqn{v_i} is 1.96 times
#' \eqn{1 / (n_i - 3)}; the fixed effect interval for the correlation
#' between the constructs is 0.401 to 0.588.
#'
#' With \code{sampling_covariance}, the first-order delta method propagates
#' the full study covariance through the Fisher transformation of the corrected
#' correlation. The covariance includes the sampling variance of the observed
#' correlation. Supply the actual covariances among estimates from shared
#' observations. The fitted table records the Fisher-scale sampling variances
#' in the \code{sampling_variances} attribute.
#'
#' The default treats reliabilities as known constants. When they are
#' estimates, from the same samples or from other sources, their sampling
#' error is a further source of uncertainty in each corrected correlation
#' that \eqn{v_i} does not include, and the intervals are then narrower than
#' the total uncertainty warrants, by an amount that depends on how
#' precisely the reliabilities are known. Because \eqn{v_i} grows with the
#' magnitude of the study's own correlation, a study whose corrected
#' correlation is larger in magnitude receives less weight, which moves the
#' pooled estimate toward zero. In simulations run for this function (10
#' studies, a correlation of 0.5 between the constructs, reliabilities from
#' 0.60 to 0.95, 30 to 400 observations per study, and 4,000 sets of
#' studies per condition, so that a coverage rate near 0.95 has a Monte
#' Carlo standard error of about 0.0035), the pooled estimate was, on
#' average, about 0.003 to 0.015 below the construct correlation on the
#' Fisher's \emph{Z} scale, depending on the condition. When the effects
#' were homogeneous, the fixed effect interval covered at the nominal 0.95
#' within Monte Carlo error (0.950 to 0.955; 0.80 to 0.83 with the variance
#' of an uncorrected correlation). With heterogeneous effects (a
#' between-study standard deviation of 0.15 on the Fisher's \emph{Z} scale
#' of the construct correlations), the interval for tau-squared covered at
#' 0.95 to 0.97 (0.79 to 0.85 with the variance of an uncorrected
#' correlation) and the Hartung--Knapp interval at 0.93 to 0.95. The delta
#' method approximation is poorer when \eqn{n_i} is small or a corrected
#' correlation is near 1 in magnitude: for a correlation of 0.7 between the
#' constructs, reliabilities of 0.7, and 60 observations per study, a
#' corrected correlation reached 1 in 7 percent of the sets of studies,
#' and in the rest the pooled estimate was, on average, about 0.08 below
#' the construct correlation on the Fisher's \emph{Z} scale and the
#' intervals covered at 0.84 to 0.87. The artifact distribution methods of
#' Hunter and Schmidt (2004) are not implemented. A corrected correlation
#' that reaches or exceeds 1 in magnitude (possible when an observed
#' \eqn{r} outruns the supplied reliabilities) is an error at the pooling
#' stage, unlike the single-study \code{\link{correction_for_attenuation}},
#' which reports it with a warning: \eqn{\mathrm{atanh}} is undefined
#' there.
#'
#' @return A \code{data.frame} (class \code{dmar_meta}, a
#'   \code{\link{dmar_tbl}}) with the same
#'   rows and attributes as \code{\link{meta_es}}: the \code{estimate},
#'   \code{ci_lower} / \code{ci_upper}, and prediction interval rows
#'   in the correlation metric; the \code{se}, \code{test_statistic}, and
#'   heterogeneity rows on the Fisher's \emph{Z} scale where the model lives.
#'   The reference distribution of \code{test_statistic} is in the
#'   \code{test_distribution} and \code{test_df} attributes (Student's
#'   \emph{t} on \eqn{k - 1} degrees of freedom under the Hartung--Knapp
#'   adjustment, the standard normal without it).
#'   With reliabilities supplied, every row describes the corrected
#'   correlations, with the sampling variances given in Details.
#'   When the Hartung--Knapp adjustment is applied, the attributes
#'   \code{hartung_knapp_q} and \code{se_conventional} hold the weighted
#'   residual mean square and the conventional standard error, both on the
#'   Fisher's \emph{Z} scale.
#'
#' @template fitted_table_identity
#' @references
#' Hunter, J. E., & Schmidt, F. L. (2004). \emph{Methods of meta-analysis:
#'   Correcting error and bias in research findings} (2nd ed.). Sage.
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{meta_es}} for the engine;
#'   \code{\link{correction_for_attenuation}} for the single-study
#'   correction and its connection to latent variable modeling;
#'   \code{\link{reliability}} for estimating the reliabilities;
#'   \code{\link{convert_r_Z}} / \code{\link{convert_Z_r}} for the
#'   transformation used.
#'
#' @family meta-analysis
#'
#' @keywords models
#'
#' @examples
#' # Five validity studies of the same selection instrument.
#' r <- c(0.28, 0.35, 0.22, 0.40, 0.31)
#' n <- c(120, 85, 200, 60, 150)
#' meta_r(r, n)
#'
#' # The same studies corrected for criterion unreliability (reliability
#' # 0.80 in every study): the construct-level validity. Its interval is
#' # wider than the one above: the correction spreads the corrected
#' # correlations farther apart and enlarges their sampling variances.
#' meta_r(r, n, reliability_y = 0.80)
#'
#' @export
meta_r <- function(r, n, reliability_x = NULL, reliability_y = NULL,
                   method = c("reml", "pm", "dl", "fe"),
                   hartung_knapp = TRUE, conf_level = 0.95,
                   sampling_covariance = NULL) {
  if (!missing(method)) {
    .dmar_check_method(method, "method")
  }
  .dmar_check_conf_level(conf_level)
  k <- length(r)
  if (!is.numeric(r) || k < 2L || anyNA(r) || any(abs(r) >= 1)) {
    .dmar_refuse_argument(
      "'r' must be two or more correlations, each in (-1, 1).",
      arg = "r"
    )
  }
  if (!is.numeric(n) || length(n) != k || anyNA(n) || any(n < 4) ||
        any(!is.finite(n)) || any(n != round(n))) {
    .dmar_refuse_argument(
      "'n' must give an integer sample size (>= 4) for each study.",
      arg = "n"
    )
  }
  expand_rel <- function(rel, nm) {
    if (is.null(rel)) {
      return(rep(1, k))
    }
    if (!is.numeric(rel) || anyNA(rel) || any(rel <= 0) || any(rel > 1) ||
          !(length(rel) %in% c(1L, k))) {
      .dmar_refuse_argument(
        sprintf("'%s' must be in (0, 1], length 1 or one per study.", nm),
        arg = nm
      )
    }
    rep(rel, length.out = k)
  }
  rxx <- expand_rel(reliability_x, "reliability_x")
  ryy <- expand_rel(reliability_y, "reliability_y")

  r_use <- r/sqrt(rxx*ryy)
  if (any(abs(r_use) >= 1)) {
    .dmar_refuse_argument(c(
      "After the attenuation correction at least one correlation reaches ",
      "or exceeds 1 in magnitude; the supplied reliabilities cannot ",
      "support these observed correlations."
    ), arg = NULL)
  }

  # The corrected correlations on the Fisher Z scale, with the sampling
  # variances the correction implies (R/meta_internals.R, section D). With
  # no reliabilities these are atanh(r) and 1 / (n - 3) exactly.
  z <- .meta_r_yivi(r, n, rxx, ryy)
  yi <- z[["yi"]]
  vi <- z[["vi"]]
  if (!is.null(sampling_covariance)) {
    if (!is.list(sampling_covariance) || length(sampling_covariance) != k) {
      .dmar_refuse_argument(
        "Supply one sampling covariance matrix per independent study.",
        arg = "sampling_covariance"
      )
    }
    vi <- vapply(seq_len(k), function(i) {
      .meta_r_study_variance(sampling_covariance[[i]], r_use[i], rxx[i], ryy[i],
        fixed_x = is.null(reliability_x), fixed_y = is.null(reliability_y)
      )
    }, numeric(1))
  }
  fit <- .meta_fit(yi, vi,
    method = match.arg(method),
    hartung_knapp = hartung_knapp, conf_level = conf_level,
    transform = tanh,
    scale_note = " (on the Fisher Z scale)"
  )
  out <- .meta_table(fit, conf_level = conf_level, transform = tanh)
  if (is.null(sampling_covariance)) return(out)
  attr(out, "sampling_variances") <- unname(vi)
  .dmar_seal_result(out)
}

.meta_r_study_variance <- function(S, corrected, rx, ry, fixed_x, fixed_y) {
  nm <- c("r", "reliability_x", "reliability_y")
  if (!is.matrix(S) || !is.numeric(S) || is.complex(S) ||
        !identical(dim(S), c(3L, 3L)) || any(!is.finite(S)) ||
        !setequal(rownames(S), nm) || !setequal(colnames(S), nm)) {
    .dmar_refuse_argument(
      base::c(
        "Each study needs a finite covariance matrix named for r, ",
        "reliability_x and reliability_y."
      ),
      arg = "sampling_covariance"
    )
  }
  S <- S[nm, nm, drop = FALSE]
  tol <- 100*.Machine$double.eps*max(abs(S))
  if (max(abs(S - t(S))) > tol || min(diag(S)) < 0 ||
        min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) < -tol ||
        (fixed_x && any(S[2L, ] != 0)) || (fixed_y && any(S[3L, ] != 0))) {
    .dmar_refuse_argument(
      base::c(
        "Sampling covariance must be symmetric and positive semidefinite, ",
        "with zero entries for omitted reliabilities."
      ),
      arg = "sampling_covariance"
    )
  }
  gradient <- c(1/sqrt(rx*ry), -corrected/(2*rx), -corrected/(
                                                              2*ry))/
    (1 - corrected^2)
  variance <- drop(crossprod(gradient, S %*% gradient))
  if (!is.finite(variance) || variance <= 0) {
    .dmar_refuse_argument(
      "Each corrected Fisher correlation requires positive sampling variance.",
      arg = "sampling_covariance"
    )
  }
  variance
}
