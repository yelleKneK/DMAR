#' Density of the Noncentral t Distribution
#'
#' Evaluate the noncentral t density for plotting or numerical analysis.
#' For large noncentralities this function integrates the conditional
#' normal density over the independent chi-square denominator. It uses
#' the same density evaluator as the noncentral t interval calculations.
#'
#' @param x Numeric vector of evaluation points. Infinite points have
#'   zero density. Missing points have missing density.
#' @param df A positive number of degrees of freedom. Positive infinity
#'   gives the limiting normal distribution with unit variance.
#' @param ncp Finite noncentrality, either one value or one per point.
#' @return A numeric vector of densities at the supplied points.
#' @seealso \code{\link{ci_nc_t}}, \code{stats::dt}
#' @examples
#' density_nc_t(c(39, 40, 41), df = 40, ncp = 40)
#' @export
density_nc_t <- function(x, df, ncp = 0) {
  if (!is.numeric(x) || !is.null(dim(x))) {
    .dmar_refuse_argument("x must be a numeric vector.", arg = "x")
  }
  if (!is.numeric(df) || length(df) != 1L || is.na(df) || df <= 0) {
    .dmar_refuse_argument("df must be a single positive number.", arg = "df")
  }
  if (!is.numeric(ncp) || !is.null(dim(ncp)) ||
        !length(ncp) %in% c(1L, length(x)) || any(!is.finite(ncp))) {
    .dmar_refuse_argument("Give one finite ncp or one per evaluation point.",
      arg = "ncp"
    )
  }
  if (is.infinite(df)) return(stats::dnorm(x, mean = ncp))
  out <- x
  out[is.infinite(x)] <- 0
  use <- is.finite(x)
  if (any(use)) out[use] <- .nc_t_density(x[use], df, rep_len(
    ncp,
    length(x)
  )[use])
  out
}
