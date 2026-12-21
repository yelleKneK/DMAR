#' Ordinal ULS Fit and Polychoric Residual Intervals
#'
#' Estimates the population RMSEA for an ordinal model fitted with
#' unweighted least squares, using Lai's bias correction and Wald interval
#' on the discrepancy scale. Reports fitted residuals for the latent
#' response correlations with their first-order uncertainty.
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param fit A converged, identified, single-group \pkg{lavaan} ULS fit
#'   on complete observations. All observed variables must be ordered and
#'   all thresholds freely estimated. No equality constraints, exogenous
#'   covariates or sampling weights are supported.
#' @param conf_level Confidence level for the RMSEA interval and each
#'   pointwise residual interval. Defaults to 0.95.
#' @details The target is the square root of the minimized population ULS
#'   discrepancy per degree of freedom for the latent response correlations.
#'   The curvature of the fitted discrepancy and the joint covariance of
#'   sample thresholds and polychoric correlations give its second-order
#'   bias correction. The Wald interval on the discrepancy scale uses the
#'   gradient at the observed moments. Negative endpoints and estimates
#'   are truncated to zero before the square-root transform. Wald inference
#'   is first-order and can be unstable near exact fit or sparse categories.
#'
#'   Residual uncertainty includes estimation of all free model parameters.
#'   The residual table includes two-sided tests of zero residual and their
#'   Holm adjustments across item pairs. Saturated threshold moments are
#'   included in the propagation of uncertainty. The intervals are pointwise.
#' @return A table with \code{estimate}, \code{ci_lower}, \code{ci_upper},
#'   \code{df}, \code{N}, the \code{raw_discrepancy}, its estimated
#'   \code{bias}, and its \code{discrepancy_se}. The \code{residuals}
#'   attribute contains one row per observed item pair.
#' @references Lai, K. (2020). Correct point estimator and confidence interval
#'   for RMSEA given categorical data. \emph{Structural Equation Modeling,
#'   27}, 678--695. \doi{10.1080/10705511.2019.1687302}
#' @seealso \code{\link{sem_fit_measures}}, \code{\link{sem_local_fit}}
#' @examples
#' items <- lavaan::HolzingerSwineford1939[paste0("x", 1:6)]
#' items[] <- lapply(items, function(x) ordered(x > stats::median(x)))
#' model <- "a =~ x1+x2+x3; b =~ x4+x5+x6"
#' fit <- lavaan::cfa(model, items, ordered = names(items), estimator = "ULS")
#' sem_fit_ordinal(fit)
#' @export
sem_fit_ordinal <- function(fit, conf_level = 0.95) {
  .sem_probability(conf_level, "conf_level")
  opt <- .sem_fit_check(fit)
  variables <- lavaan::lavNames(fit, "ov")
  pt <- lavaan::parTable(fit)
  if (lavaan::lavInspect(fit, "ngroups") != 1L ||
        !setequal(variables, lavaan::lavNames(fit, "ov.ord")) ||
        opt$estimator != "ULS" || opt$conditional.x ||
        any(pt$op %in% c("==", "<", ">", ":=")) ||
        any(pt$op == "|" & pt$free == 0L) ||
        length(lavaan::lavNames(fit, "ov.x")) ||
        !identical(fit@Data@data.type, "full") ||
        isTRUE(opt[[".sampling.weights"]]) ||
        anyNA(lavaan::lavInspect(fit, "data"))) {
    .dmar_refuse(c(
      "Use single-group ULS on complete ordered observations, with free ",
      "thresholds and without constraints, weights or exogenous covariates."
    ), "unsupported_model")
  }
  observed <- lavaan::lavInspect(fit, "wls.obs")
  n <- lavaan::lavInspect(fit, "nobs")
  df <- as.numeric(lavaan::fitMeasures(fit, "df"))
  if (df <= 0 || length(observed) != nrow(lavaan::lavInspect(fit, "gamma"))) {
    .dmar_refuse("Positive df and a joint moment covariance are required.",
                 "computation_failed")
  }
  D <- lavaan::lavInspect(fit, "delta")
  H <- lavaan::lavInspect(fit, "hessian")
  Gamma <- lavaan::lavInspect(fit, "gamma")
  W <- lavaan::lavInspect(fit, "wls.v")
  if (max(abs(W - diag(nrow(W)))) > 1e-8 || any(!is.finite(Gamma)) ||
        qr(D)$rank != ncol(D)) {
    .dmar_refuse("ULS must use unit weights and identified moment derivatives.",
                 "computation_failed")
  }
  Ch <- tryCatch(chol(H), error = function(e) NULL)
  if (is.null(Ch)) {
    .dmar_refuse("The ULS discrepancy has no positive definite local Hessian.",
                 "computation_failed")
  }
  # Differentiate the residual vector through its ULS minimum.
  jac <- diag(nrow(D)) - tcrossprod(D %*% chol2inv(Ch), D)
  residual <- observed - lavaan::lavInspect(fit, "wls.est")
  raw <- sum(residual^2)
  bias <- sum(jac*t(Gamma))/n
  se <- 2*sqrt(max(0, drop(crossprod(residual, Gamma %*% residual)))/n)
  z <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)
  value <- sqrt(pmax(raw - bias + c(0, -z, z)*se, 0)/df)
  sel <- which(grepl("~~", names(observed), fixed = TRUE))
  v <- diag(jac %*% Gamma %*% t(jac))[sel]/n
  s <- sqrt(pmax(0, v))
  e <- as.numeric(residual[sel])
  statistic <- rep(NA_real_, length(e))
  idx <- s > sqrt(.Machine$double.eps)
  statistic[idx] <- e[idx]/s[idx]
  p <- 2*stats::pnorm(abs(statistic), lower.tail = FALSE)
  detail <- data.frame(term = names(observed)[sel], estimate = e, se = s,
                       ci_lower = e - z*s, ci_upper = e + z*s, p_value = p,
                       p_adjusted = stats::p.adjust(p, "holm"))
  out <- data.frame(term = "rmsea_uls", estimate = value[1],
                    ci_lower = value[2],
                    ci_upper = value[3], df = df, N = n,
                    raw_discrepancy = raw, bias = bias, discrepancy_se = se)
  attr(out, "residuals") <- detail
  .as_dmar_tbl(out, conf_level = conf_level)
}
