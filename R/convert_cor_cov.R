#' Correlation Matrix to Covariance Matrix Conversion
#'
#' Rescales a correlation matrix into the covariance matrix implied by
#' a set of standard deviations, the inverse of the standardization
#' that produces a correlation matrix from a covariance matrix. Useful
#' when a published article reports correlations and standard
#' deviations but an analysis needs the covariances.
#'
#' @param cor_mat The correlation matrix to be converted
#' @param sd A vector that contains the standard deviations of the variables in
#'   the correlation matrix
#' @param discrepancy A small nonnegative tolerance (near 0; default
#'   \code{1e-5}). A value on the main diagonal of the correlation matrix is
#'   treated as equal to 1 when it is within \code{discrepancy} of 1, that is,
#'   when \eqn{|d - 1| \le} \code{discrepancy}
#'
#' @details The correlation matrix to convert can be either symmetric or
#' triangular. The covariance matrix returned is always a symmetric matrix.
#'
#' @return A square numeric matrix giving the covariance matrix
#'   implied by the supplied correlation matrix and standard
#'   deviations, with the same row / column names as \code{cor_mat}.
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @examples
#' Cor.Mat <- rbind(
#'   c(1.0000, 0.8254, 0.4261, 0.6237, 0.5901, 0.1564, 0.1551),
#'   c(0.8254, 1.0000, 0.5583, 0.5967, 0.6692, 0.1877, 0.2246),
#'   c(0.4261, 0.5583, 1.0000, 0.4933, 0.4455, 0.1472, 0.3433),
#'   c(0.6237, 0.5967, 0.4933, 1.0000, 0.6403, 0.1160, 0.5316),
#'   c(0.5901, 0.6692, 0.4455, 0.6403, 1.0000, 0.3769, 0.5742),
#'   c(0.1564, 0.1877, 0.1472, 0.1160, 0.3769, 1.0000, 0.2833),
#'   c(0.1551, 0.2246, 0.3433, 0.5316, 0.5742, 0.2833, 1.0000)
#' )
#' colnames(Cor.Mat) <- rownames(Cor.Mat) <- c(
#'   "rating", "complaints", "privileges",
#'   "learning", "raises", "critical", "advance"
#' )
#'
#' SDs <- c(
#'   12.172562, 13.314757, 12.235430, 11.737013, 10.397226, 9.894908,
#'   10.288706
#' )
#' convert_cor_cov(cor_mat = Cor.Mat, sd = SDs)
#'
#' @note
#' The correlation matrix input should be a square matrix, and the length of
#' \code{sd} should be equal to the number of variables in the correlation
#' matrix (i.e., the number of rows/columns).
#' Sometimes the correlation matrix input may not have exactly 1's on the main
#' diagonal, due to, e.g., rounding; \code{discrepancy} specifies the allowable
#' discrepancy so that the function still considers the input as a correlation
#' matrix and can proceed
#' (but the function does not change the numbers on the main diagonal).
#'
#' @keywords design
#'
#' @family parameterization conversions
#'
#' @export

convert_cor_cov <- function(cor_mat, sd, discrepancy = 1e-5) {
  if (!is.matrix(cor_mat) || !is.numeric(cor_mat) ||
        nrow(cor_mat) != ncol(cor_mat) || nrow(cor_mat) == 0L ||
        any(!is.finite(cor_mat))) {
    .dmar_refuse_argument(
      "'cor_mat' must be a finite, square numeric matrix.",
      arg = "cor_mat"
    )
  }
  if (!is.numeric(sd) || length(sd) != nrow(cor_mat) ||
        any(!is.finite(sd)) || any(sd <= 0)) {
    .dmar_refuse_argument(
      "'sd' must have one positive standard deviation for each variable.",
      arg = c("sd", "cor_mat")
    )
  }
  if (!is.numeric(discrepancy) || length(discrepancy) != 1L ||
        !is.finite(discrepancy) || discrepancy < 0) {
    .dmar_refuse_argument(
      "'discrepancy' must be one finite nonnegative number.",
      arg = "discrepancy"
    )
  }
  if (any(abs(diag(cor_mat) - 1) > discrepancy)) {
    .dmar_refuse_argument(
      base::c(
        "A diagonal entry of 'cor_mat' differs from 1 by more than ",
        "'discrepancy'."
      ),
      arg = c("cor_mat", "discrepancy")
    )
  }

  diag(cor_mat) <- 1
  upper <- upper.tri(cor_mat)
  lower <- lower.tri(cor_mat)
  if (all(cor_mat[upper] == 0)) {
    cor_mat[upper] <- t(cor_mat)[upper]
  } else if (all(cor_mat[lower] == 0)) {
    cor_mat[lower] <- t(cor_mat)[lower]
  } else if (!isSymmetric(unname(cor_mat))) {
    .dmar_refuse_argument(
      "'cor_mat' must be a symmetric or triangular matrix.",
      arg = "cor_mat"
    )
  } else {
    # isSymmetric() permits rounding error. Use one copy of each correlation.
    cor_mat[upper] <- t(cor_mat)[upper]
  }
  labels <- if (is.null(colnames(cor_mat))) rownames(cor_mat) else colnames(
    cor_mat
  )
  cov_mat <- cor_mat*tcrossprod(as.double(sd))
  dimnames(cov_mat) <- if (is.null(labels)) NULL else list(labels, labels)
  cov_mat
}
