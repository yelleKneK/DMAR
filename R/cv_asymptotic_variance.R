#' Estimate the Asymptotic Variance of a Coefficient of Variation
#'
#' @description Estimate the variance of the limiting distribution of the
#'   sample coefficient of variation multiplied by the square root of the
#'   sample size after centering at the population coefficient.
#' @param data A numeric vector of at least four finite observations with
#'   a positive mean. A nonpositive or numerically zero mean raises
#'   \code{dmar_mean_nonpositive}.
#' @return A number, the raw Equation 32 estimate reported as
#'   \code{v2_n} by \code{\link{mr_cv}}, before its stopping-rule
#'   bound. Dividing by the sample size gives the first-order variance
#'   estimate of the sample coefficient of variation. Zero and negative
#'   estimates are retained and are unusable for the stopping rule.
#' @details The expression uses the sample variance and the unbiased
#'   third and fourth central moments. For the normal-theory variance
#'   based on parameters, see \code{\link{var_cv}}.
#' @inherit unbiased_central_moments references
#' @examples
#' cv_asymptotic_variance(c(3, 5, 6, 9, 15, 19))
#' @export
cv_asymptotic_variance <- function(data) {
  .mr_cv_check_data(data)
  .mr_cv_estimate(data)[["v2"]]
}
