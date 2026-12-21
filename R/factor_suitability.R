#' KMO Measures and Bartlett's Test of an Identity Correlation Matrix
#'
#' Compare squared correlations with squared partial correlations
#' controlling all other items, both overall and by item (Kaiser and Rice,
#' 1974). Bartlett's approximate chi-square test of an identity population
#' correlation matrix assumes independent multivariate normal observations
#' and a common Pearson sample. Neither diagnostic determines the number
#' of factors or establishes that a proposed factor model fits.
#'
#' @inheritParams item_correlations
#' @return A \code{\link{dmar_tbl}} with an overall KMO, one item measure
#'   of sampling adequacy per item and Bartlett's statistic, degrees of
#'   freedom and p-value. Bartlett's row identifies the reason when the
#'   ordered or pairwise data basis does not support its reference
#'   distribution. A KMO with zero denominator is undefined.
#'   The \code{correlations} attribute contains the pairwise methods,
#'   sample sizes, matrix and thresholds from \code{\link{item_correlations}}.
#' @references Kaiser, H. F., and Rice, J. (1974). Little Jiffy, Mark IV.
#'   Educational and Psychological Measurement, 34, 111-117.
#'   \doi{10.1177/001316447403400115}.
#'   Bartlett, M. S. (1950). Tests of significance in factor analysis.
#'   British Journal of Statistical Psychology, 3, 77-85.
#' @examples
#' factor_suitability(iris[1:4])
#' @export
factor_suitability <- function(data, items = NULL, ordered = NULL,
                               missing = c("listwise", "pairwise")) {
  missing <- match.arg(missing)
  correlations <- item_correlations(data, items, ordered, missing)
  R <- attr(correlations, "correlation")
  basis <- attr(correlations, "sample_basis")
  if (!isTRUE(basis$positive_definite)) {
    .dmar_refuse_argument(
      base::c(
        "Sampling adequacy requires a positive-definite observed ",
        "correlation matrix."
      ),
      arg = "data"
    )
  }
  partial <- stats::cov2cor(chol2inv(chol(R)))
  r2 <- R^2
  diag(r2) <- diag(partial) <- 0
  ratio <- function(r, q) ifelse(r + q > 0, r/(r + q), NA_real_)
  squared <- rowSums(r2)
  squared_partial <- rowSums(partial^2)
  p <- nrow(R)
  df <- p*(p - 1)/2
  N <- basis$n_used
  supported <- !length(basis$ordered) && all(correlations$n == N) && N > p
  chi <- if (supported) {
    -(N - 1 - (2*p + 5)/6)*as.numeric(determinant(R, logarithm = TRUE)$modulus)
  } else {
    NA_real_
  }
  note <- if (!supported) {
    base::paste0(
      "Bartlett's approximation requires a common Pearson sample with N ",
      "greater than the item count."
    )
  } else {
    NA_character_
  }
  out <- data.frame(
    term = c("kmo", rep("item_msa", p), "bartlett"),
    item = c(NA_character_, rownames(R), NA_character_),
    estimate = c(
      ratio(sum(squared), sum(squared_partial)),
      ratio(squared, squared_partial), chi
    ),
    df = c(rep(NA_real_, p + 1L), if (supported) df else NA_real_),
    p_value = c(rep(NA_real_, p + 1L), stats::pchisq(chi, df,
      lower.tail = FALSE
    )),
    diagnostic = c(rep(NA_character_, p + 1L), note)
  )
  attr(out, "correlations") <- correlations
  .as_dmar_tbl(out)
}
