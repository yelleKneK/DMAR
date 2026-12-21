#' Meta-Analysis of Independent Study Ratio Effects
#'
#' Pool log risk ratios, odds ratios, hazard ratios, or response ratios
#' with the same estimator and interval calculations as \code{\link{meta_es}}.
#' @param log_ratio The natural logarithm of each study's ratio effect.
#'   Use the same effect definition and direction in every study.
#' @param variance Sampling variances on the natural log ratio scale.
#' @param measure Ratio measure common to the supplied studies.
#' @param method,hartung_knapp,conf_level Passed to \code{\link{meta_es}}.
#' @details Estimates and confidence and prediction limits are exponentiated.
#'   The standard error and heterogeneity parameters remain on the log
#'   scale. The test of a zero mean log ratio tests a ratio of one. With
#'   random effects the back-transformed average is a geometric mean.
#' @return The fitted table described by \code{\link{meta_es}}, with the
#'   ratio measure and estimation scale recorded as attributes.
#' @examples
#' meta_ratio(log(c(1.2, 1.5, 0.9)), c(0.03, 0.05, 0.04), "risk_ratio")
#' @export
meta_ratio <- function(log_ratio, variance,
                       measure = c("risk_ratio", "odds_ratio", "hazard_ratio",
                                   "response_ratio"),
                       method = c("reml", "pm", "dl", "fe"),
                       hartung_knapp = TRUE, conf_level = 0.95) {
  if (!missing(measure)) .dmar_check_method(measure, "measure")
  if (!missing(method)) .dmar_check_method(method, "method")
  measure <- match.arg(measure)
  method <- match.arg(method)
  .meta_check_yivi(log_ratio, variance)
  .dmar_check_conf_level(conf_level)
  fit <- .meta_fit(log_ratio, variance, method, hartung_knapp, conf_level,
                   transform = exp, scale_note = " (on the log ratio scale)")
  out <- .meta_table(fit, conf_level, transform = exp)
  attr(out, "measure") <- measure
  attr(out, "estimation_scale") <- "log ratio"
  .dmar_seal_result(out)
}
