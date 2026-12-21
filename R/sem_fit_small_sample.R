#' Small-Sample Corrections to Normal-Theory Covariance Model Fit
#'
#' Applies a requested correction to the likelihood ratio statistic of a
#' continuous single-group covariance structure model. Herzog and Boomsma
#' (2009) studied these corrections at N = 50 to 200 under normal sampling.
#' The example requires the suggested package \pkg{lavaan}.
#' @param fit A single-group continuous ML covariance model fitted with
#'   \code{likelihood = "wishart"} on complete observations or a covariance
#'   matrix. Its test uses \eqn{N-1} times the minimum discrepancy.
#' @param correction One of \code{"swain"} (covariance structure),
#'   \code{"yuan"} (first-order factor model), or \code{"bartlett"}
#'   (unrestricted factor analysis, including an unrestricted single factor).
#' @param conf_level Confidence level for the noncentrality-based RMSEA
#'   interval, default 0.90 as in the source study.
#' @details The multiplier corrects the target model only. The independence
#'   model statistic used for TLI and CFI retains its original scale.
#'   These approximations depend on the distribution, dimension and model.
#'   A very small or misspecified model can still have poor coverage.
#' @return One row with sample and model dimensions, correction factor,
#'   original and corrected statistics, p-value, RMSEA and interval, TLI,
#'   and CFI. TLI and CFI are unavailable for a degenerate baseline.
#' @references Herzog, W., & Boomsma, A. (2009). Small-sample robust
#'   estimators of noncentrality-based and incremental model fit.
#'   \emph{Structural Equation Modeling, 16}, 1--27.
#'   \doi{10.1080/10705510802561279}
#' @seealso \code{\link{sem_fit_measures}}
#' @examples
#' model <- "visual =~ x1+x2+x3+x4"
#' fit <- lavaan::cfa(model, lavaan::HolzingerSwineford1939,
#'                    likelihood = "wishart")
#' sem_fit_small_sample(fit, "swain")
#' @export
sem_fit_small_sample <- function(fit, correction, conf_level = 0.90) {
  opt <- .sem_fit_check(fit)
  .dmar_check_method(correction, "correction")
  correction <- match.arg(correction, c("swain", "yuan", "bartlett"))
  .sem_probability(conf_level, "conf_level")
  if (lavaan::lavInspect(fit, "ngroups") != 1L ||
        opt$estimator != "ML" || opt$likelihood != "wishart" ||
        !identical(opt$test[1L], "standard") || isTRUE(opt$meanstructure) ||
        isTRUE(opt[[".sampling.weights"]]) || isTRUE(opt$conditional.x) ||
        length(lavaan::lavNames(fit, "ov.x")) ||
        length(lavaan::lavNames(fit, "ov.ord")) ||
        lavaan::lavInspect(fit, "nlevels") > 1L) {
    .dmar_refuse(c(
      "Use one complete continuous covariance model with normal-theory ",
      "Wishart ML, a standard test and no conditional variables or means."
    ), "unsupported_model")
  }
  pt <- lavaan::parTable(fit)
  load <- pt[pt$op == "=~", ]
  lv <- lavaan::lavNames(fit, "lv")
  observed <- lavaan::lavNames(fit, "ov")
  p <- length(observed)
  k <- length(lv)
  if (any(pt$op %in% c(">", "<"))) {
    .dmar_refuse("Inequality constraints require a different reference test.",
                 "unsupported_model")
  }
  df <- unname(lavaan::fitMeasures(fit, "df"))
  if (correction != "swain") {
    cross <- pt$op == "~~" & pt$lhs != pt$rhs & pt$lhs %in% observed &
      pt$rhs %in% observed & (pt$free > 0L | abs(pt$est) > 1e-8)
    if (!k || !all(load$rhs %in% observed) || any(pt$op %in% c("~", "==")) ||
          any(cross) || !setequal(load$rhs, observed)) {
      .dmar_refuse("This multiplier requires a first-order factor model.",
                   "unsupported_model")
    }
    # For several factors, Bartlett's expansion assumes unrestricted loadings.
    expected_df <- p*(p + 1)/2 - (p*k + p - k*(k - 1)/2)
    unrestricted <- df == expected_df && nrow(load) == p*k &&
      (k == 1L || (!is.null(load$efa) && all(nzchar(load$efa))))
    if (correction == "bartlett" && !unrestricted) {
      .dmar_refuse("Bartlett's factor model must have unrestricted loadings.",
                   "unsupported_model")
    }
  }
  f <- lavaan::fitMeasures(fit, c("chisq", "df", "baseline.chisq",
                                  "baseline.df"))
  N <- lavaan::lavInspect(fit, "ntotal")
  n <- N - 1
  if (!is.finite(df) || df <= 0 || df >= p*(p + 1)/2 || N <= p) {
    .dmar_refuse("The correction requires N > p and a regular positive df.",
                 "unsupported_model")
  }
  q <- (sqrt(1 + 4*p*(p + 1) - 8*df) - 1)/2
  cubic <- function(x) x*(2*x^2 + 3*x - 1)
  multiplier <- switch(correction,
    swain = 1 - (cubic(p) - cubic(q))/(12*df*n),
    yuan = 1 - (2*k + 2*p + 7)/(6*n),
    bartlett = 1 - (4*k + 2*p + 5)/(6*n)
  )
  if (!is.finite(multiplier) || multiplier <= 0) {
    .dmar_refuse("The requested small-sample multiplier is nonpositive.",
                 "unsupported_model")
  }
  raw <- unname(f[["chisq"]])
  adjusted <- multiplier*raw
  ci <- .sem_ncp_bounds(adjusted, df, conf_level)
  base <- unname(f[["baseline.chisq"]] - f[["baseline.df"]])
  target <- max(0, adjusted - df)
  cfi <- tli <- NA_real_
  if (is.finite(base) && base > 0) {
    cfi <- 1 - target/max(target, base)
    tli <- 1 - (adjusted/df - 1)/(base/f[["baseline.df"]])
  }
  out <- data.frame(
    correction = correction, N = N, indicators = p, factors = k, df = df,
    multiplier = multiplier, chisq = raw, chisq_corrected = adjusted,
    p_value = stats::pchisq(adjusted, df, lower.tail = FALSE),
    rmsea = sqrt(target/(df*n)),
    rmsea_ci_lower = sqrt(ci[["lower"]]/(df*n)),
    rmsea_ci_upper = sqrt(ci[["upper"]]/(df*n)), tli = tli, cfi = cfi
  )
  .as_dmar_tbl(out, conf_level = conf_level)
}
