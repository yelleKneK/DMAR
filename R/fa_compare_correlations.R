#' Compare Factor Correlations Under Three Measurement Procedures
#'
#' Estimates each pairwise factor correlation under joint ML, local
#' structural-after-measurement (SAM), and Spearman's correction for
#' attenuation of equal-weight sums using standalone model-implied omegas.
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @inheritParams fa_compare_loadings
#' @details All three procedures use the same complete cases. Joint ML
#' fits the correlated factor model. Local SAM uses separate measurement
#' blocks and a saturated structural covariance model. The correction for
#' attenuation divides the correlation of the two sums by the square root
#' of the product of their model-implied reliabilities. Sum scores use the
#' supplied item coding and original units. Apply intended reverse scoring
#' before fitting. For comparison, all three estimates are oriented toward
#' the first item of each factor. The signed association between that factor
#' and its supplied sum determines the sign used for the correction.
#'
#' With a correctly specified congeneric model and uncorrelated errors,
#' these procedures target the same population factor correlation. Model
#' misspecification and sampling error can produce different values. A
#' correction exceeding one in absolute value is retained. If a sum has
#' zero model-implied common variance, its correction is undefined.
#' @return A table of pairs with \code{joint_ml}, \code{local_sam},
#'   \code{spearman_omega}, \code{sum_correlation}, the two standalone
#'   reliabilities and the complete-case sample size. The \code{rows_used}
#'   attribute identifies the original records. The \code{sum_orientation}
#'   attribute identifies the sign of each sum relative to the marker.
#' @seealso \code{\link{fa_compare_loadings}},
#'   \code{\link{sem_sam_correlations}}, \code{\link{reliability_omega}}
#' @examples
#' blocks <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6),
#'                speed = paste0("x", 7:9))
#' fa_compare_correlations(lavaan::HolzingerSwineford1939, blocks)
#' @export
fa_compare_correlations <- function(data, factors) {
  measured <- fa_compare_loadings(data, factors, ci_method = "none")
  if (any(measured$model_fit$status != "ok")) {
    .dmar_refuse("At least one measurement model lacks a proper solution.",
                 "inadmissible")
  }
  cases <- data[measured$rows_used, , drop = FALSE]
  keys <- names(factors)
  blocks <- measured$fits$alone
  direction <- measured$orientation
  common <- residual <- sum_sign <- numeric(length(keys))
  for (i in seq_along(keys)) {
    m <- lavaan::lavInspect(blocks[[i]], "est")
    total <- sum(m$lambda)
    if (abs(total) <= sqrt(.Machine$double.eps)*sum(abs(m$lambda))) total <- 0
    common[i] <- total^2*as.numeric(m$psi)
    residual[i] <- sum(m$theta)
    sum_sign[i] <- sign(total)*direction$sign_alone[i]
  }
  omega <- common/(common + residual)
  joint <- lavaan::lavInspect(measured$fits$joint, "cor.lv")[keys, keys]*
    tcrossprod(direction$sign_joint)
  sam <- sem_sam_correlations(cases, factors)
  sums <- vapply(factors, function(x) rowSums(cases[x]), numeric(nrow(cases)))
  observed <- stats::cor(sums)
  ix <- match(sam$lhs, keys)
  iy <- match(sam$rhs, keys)
  r <- observed[cbind(ix, iy)]
  denom <- sqrt(omega[ix]*omega[iy])
  correction <- rep(NA_real_, length(r))
  ok <- denom > 0
  correction[ok] <- (r*sum_sign[ix]*sum_sign[iy])[ok]/denom[ok]
  out <- data.frame(lhs = sam$lhs, rhs = sam$rhs,
                    joint_ml = joint[cbind(ix, iy)],
                    local_sam = sam$estimate, spearman_omega = correction,
                    sum_correlation = r, omega_lhs = omega[ix],
                    omega_rhs = omega[iy], N = nrow(cases))
  attr(out, "sum_orientation") <- stats::setNames(sum_sign, keys)
  attr(out, "rows_used") <- measured$rows_used
  .as_dmar_tbl(out)
}
