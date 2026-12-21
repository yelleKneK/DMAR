#' Reliability for a Prespecified Split of a Scale
#'
#' Estimate the reliability of a total obtained by adding two prespecified
#' half scores, each of which is a unit-weighted sum of its items.
#' @inheritParams reliability_lambda6
#' @param halves List of two nonempty character vectors naming the items in
#'   each half. Sets must be disjoint. Only selected items enter the analysis.
#' @param method By default \code{"guttman"} reports four times the covariance
#'   of the two half scores divided by the total score variance.
#'   \code{"spearman_brown"} requires equal numbers of items in the halves
#'   and reports twice their correlation divided by one plus that correlation.
#' @details The Guttman coefficient is the split-specific lower bound under
#'   the classical uncorrelated-error assumptions. The choice of split is
#'   fixed across resamples. Searching observed splits for a maximum changes
#'   the estimand. The Spearman--Brown interpretation requires parallel halves.
#'   Equal item counts alone do not establish parallelism. The two formulas
#'   agree for equal half-score variances. Negative estimates are retained.
#'   Approximate case-bootstrap intervals reflect sampling of respondents
#'   for this fixed split. Summary input must name both matrix dimensions.
#' @return A fitted table with the coefficient, estimate, limits, sample
#'   size and item count. The \code{halves} attribute records the exact
#'   split. See \code{\link{reliability_lambda6}} for resampling diagnostics.
#' @references Guttman, L. (1945). A basis for analyzing test-retest
#' reliability.
#'   \emph{Psychometrika, 10}, 255--282. \doi{10.1007/BF02288892}
#' @examples
#' halves <- list(c("Murder", "Assault"), c("UrbanPop", "Rape"))
#' reliability_split_half(USArrests, halves, ci_method = "none")
#' @export
reliability_split_half <- function(data = NULL, halves, S = NULL, N = NULL,
                                   method = c("guttman", "spearman_brown"),
                                   ci_method = NULL, conf_level = 0.95,
                                   B = 2000L, seed = NULL, progress = NULL) {
  if (!missing(method)) .dmar_check_method(method, "method")
  method <- match.arg(method)
  if (!is.list(halves) || length(halves) != 2L ||
    !all(vapply(
      halves, function(h) is.character(h) && length(h) > 0L,
      logical(1)
    ))) {
    .dmar_refuse_argument("Supply two nonempty item-name vectors in halves.",
      arg = "halves"
    )
  }
  items <- unlist(halves, use.names = FALSE)
  if (anyNA(items) || any(!nzchar(items)) || anyDuplicated(items)) {
    .dmar_refuse_argument(
      "The two halves need distinct, nonmissing item names.",
      arg = "halves"
    )
  }
  if (method == "spearman_brown" && length(halves[[1L]]) != length(halves[[
    2L
  ]])) {
    .dmar_refuse_argument(
      "Spearman-Brown requires equal-length parallel halves.",
      arg = "halves"
    )
  }
  check_names <- function(labels) {
    if (anyDuplicated(labels) || !all(items %in% labels)) {
      .dmar_refuse_argument(
        "Each selected item must have one matching column name.",
        arg = c("halves", "data", "S")
      )
    }
  }
  if (!is.null(data)) {
    check_names(colnames(data))
    data <- data[, items, drop = FALSE]
  }
  if (!is.null(S)) {
    check_names(colnames(S))
    check_names(rownames(S))
    S <- S[items, items, drop = FALSE]
  }
  a <- seq_along(halves[[1L]])
  b <- length(a) + seq_along(halves[[2L]])
  score <- function(S) {
    cross <- sum(S[a, b, drop = FALSE])
    if (method == "guttman") return(4*(cross/sum(S)))
    v1 <- sum(S[a, a, drop = FALSE])
    v2 <- sum(S[b, b, drop = FALSE])
    if (v1 <= 0 || v2 <= 0) {
      .dmar_refuse_argument("Both half scores must vary for Spearman-Brown.",
        arg = "halves"
      )
    }
    r <- max(-1, min(1, cross/sqrt(v1)/sqrt(v2)))
    if (r <= -1 + 8*.Machine$double.eps) {
      .dmar_refuse_argument(
        "Spearman-Brown is undefined at perfect negative correlation.",
        arg = "halves"
      )
    }
    2*r/(1 + r)
  }
  out <- .classical_reliability(
    data, S, N, score, method, ci_method,
    conf_level,
    B, seed, progress, "reliability_split_half"
  )
  attr(out, "halves") <- halves
  .dmar_seal_result(out)
}
