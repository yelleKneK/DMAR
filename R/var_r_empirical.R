#' Estimate the Sampling Variance of Pearson Correlation From Paired Data
#'
#' Use the empirical influence function when fourth moments of the joint
#' distribution are finite and observations are independent.
#' @param x,y Paired finite numeric vectors of equal length, at least four.
#' @details Standardize both variables using empirical moments with divisor
#'   N. For standardized observations u and v and correlation r, the
#'   influence is u*v - r*(u^2 + v^2)/2. Its sample variance divided by N
#'   estimates the first-order variance. The Fisher-transformed variance
#'   follows by the delta method. For perfect correlation the Fisher
#'   transform is undefined and its variance is returned as missing.
#' @return A table giving N, the correlation, and estimated raw and
#'   Fisher-transformed sampling variances.
#' @seealso \code{\link{var_r}}
#' @references Duncan, G. T., & Layard, M. W. J. (1973). A Monte-Carlo study
#'   of asymptotically robust tests for correlation coefficients.
#'   \emph{Biometrika, 60}, 551--558. \doi{10.1093/biomet/60.3.551}
#' @examples
#' var_r_empirical(mtcars$wt, mtcars$mpg)
#' @export
var_r_empirical <- function(x, y) {
  plain <- function(x) is.numeric(x) && is.null(dim(x)) && all(is.finite(x))
  if (!plain(x) || !plain(y) || length(x) != length(y) || length(x) < 4L) {
    .dmar_refuse_argument("Supply at least four finite pairs.",
                          arg = c("x", "y"))
  }
  standardize <- function(z) {
    scale <- max(abs(z))
    if (scale > 0) z <- z/scale
    z <- z - mean(z)
    sd <- sqrt(mean(z^2))
    if (sd == 0) .dmar_refuse_argument("Both variables must vary.",
                                       arg = c("x", "y"))
    z/sd
  }
  u <- standardize(x)
  v <- standardize(y)
  r <- max(-1, min(1, mean(u*v)))
  if (identical(u, v)) r <- 1
  if (identical(u, -v)) r <- -1
  influence <- u*v - r*(u^2 + v^2)/2
  N <- length(x)
  variance <- stats::var(influence)/N
  fisher <- if (abs(r) < 1) variance/(1 - r^2)^2 else NA_real_
  .as_dmar_tbl(data.frame(term = c("N", "r", "var_r", "var_fisher_z"),
                          value = c(N, r, variance, fisher)))
}
