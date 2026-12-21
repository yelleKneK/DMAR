#' Eigenvalues After a Common-Factor Reduction
#'
#' Replace the diagonal of the observed correlation matrix with the
#' communalities estimated by an unrotated maximum likelihood common-
#' factor model using \code{\link[stats]{factanal}}. By default this is
#' the one-factor reduction used by \code{\link{parallel_analysis}}.
#' Specifying k factors instead uses the k-factor communalities for all
#' eigenvalues. Negative reduced eigenvalues are retained.
#'
#' @param S Named sample covariance or correlation matrix.
#' @param N Sample size for the fitted reduction.
#' @param nfactors Identified number of factors used to estimate communalities.
#' @return A \code{\link{dmar_tbl}} of ordered eigenvalues by rank,
#'   with attributes \code{communalities}, \code{boundary} (items at the
#'   lower uniqueness bound), and \code{method} giving N and nfactors.
#' @examples
#' reduced_eigenvalues(stats::cov(iris[1:4]), nrow(iris))
#' @export
reduced_eigenvalues <- function(S, N, nfactors = 1L) {
  S <- .fa_covariance(S, N)
  p <- nrow(S)
  .sem_scalar(nfactors, "nfactors", 1L, integer = TRUE)
  if (nfactors >= p || (p - nfactors)^2 < p + nfactors) {
    .dmar_refuse_argument(
      "This number of factors does not identify a common-factor reduction.",
      arg = "nfactors"
    )
  }
  fit <- .pa_reduced_eigen(stats::cov2cor(S), N, nfactors)
  out <- data.frame(rank = seq_len(p), eigenvalue = fit$values)
  attr(out, "communalities") <- fit$communalities
  attr(out, "boundary") <- fit$boundary
  attr(out, "method") <- list(N = N, nfactors = as.integer(nfactors))
  .as_dmar_tbl(out)
}
