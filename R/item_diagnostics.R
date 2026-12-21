#' Item-Total Correlations and Reliability After Item Deletion
#'
#' Computes Pearson correlations between each item and the equally
#' weighted sum of the scored items, and with the sum of the remaining
#' items. Alpha uses the raw covariance matrix of the remaining items.
#' Optional omega refits the one-factor model after each deletion using
#' \code{\link{reliability_omega}} and its observed-score denominator.
#' The complete-case sample for the original item set is used throughout
#' so differences across deletions refer to the same respondents.
#'
#' @param data A named data frame or matrix of numeric item scores.
#'   Reverse-score items as intended before calling this function.
#' @param items Names of at least three scored items. Defaults to all.
#' @param omega Logical. Compute omega after each deletion. At least
#'   three retained items are required to fit its one-factor model.
#' @param pattern Optional finite numeric matrix of factor pattern loadings.
#'   Rows must name each analyzed item once and columns represent factors.
#' @return A \code{\link{dmar_tbl}} with one row per item, the
#'   item-total and corrected item-total correlations, alpha if dropped,
#'   and, when requested, omega if dropped and a diagnostic for a
#'   non-estimable refit. When \code{pattern} is supplied, \code{complexity}
#'   is the squared sum of squared loadings divided by the sum of fourth
#'   powers for each item. A row of zero loadings gives \code{NA}.
#'   An undefined correlation or coefficient is
#'   \code{NA}. The \code{sample_basis} attribute records the complete
#'   sample and total row counts.
#' @examples
#' item_diagnostics(iris[1:4])
#' @export
item_diagnostics <- function(data, items = NULL, omega = FALSE, pattern =
                               NULL) {
  .dmar_check_flag(omega, "omega")
  data <- .item_frame(data, items, 3L)
  if (!all(vapply(data, is.numeric, logical(1))) ||
        any(vapply(data, function(x) any(is.infinite(x)), logical(1)))) {
    .dmar_refuse_argument("'data' must contain finite numeric scores or NA.",
      arg = "data"
    )
  }
  n_input <- nrow(data)
  data <- data[stats::complete.cases(data), , drop = FALSE]
  if (nrow(data) < 3L) {
    .dmar_refuse_argument("At least three jointly observed rows are required.",
      arg = "data"
    )
  }
  S <- stats::cov(data)
  total <- sum(S)
  corr <- function(covariance, var1, var2) {
    if (var1 <= 0 || var2 <= 0) return(NA_real_)
    covariance/sqrt(var1*var2)
  }
  out <- do.call(rbind, lapply(seq_len(ncol(data)), function(j) {
    rest <- S[-j, -j, drop = FALSE]
    row <- data.frame(
      item = names(data)[j],
      item_total = corr(sum(S[j, ]), S[j, j], total),
      corrected_item_total = corr(sum(S[j, -j]), S[j, j], sum(rest)),
      alpha_if_dropped = if (.relia_composite_varies(rest)) {
        .alpha_from_S(rest)
      } else {
        NA_real_
      }
    )
    if (omega) {
      row$omega_if_dropped <- NA_real_
      row$omega_diagnostic <- NA_character_
      if (ncol(rest) < 3L) {
        row$omega_diagnostic <- "Fewer than three items remain."
      } else {
        run <- tryCatch(
          reliability_omega(
            data = data[-j],
            ci_method = "none", denominator = "observed", missing = "listwise"
          ),
          error = identity
        )
        if (inherits(run, "error")) row$omega_diagnostic <- conditionMessage(
          run
        )
        else row$omega_if_dropped <- run$value[match("estimate", run$term)]
      }
    }
    row
  }))
  if (!is.null(pattern)) {
    if (!is.matrix(pattern) || !is.numeric(pattern) || !ncol(pattern) ||
          any(!is.finite(pattern)) || is.null(rownames(pattern)) ||
          anyDuplicated(rownames(pattern)) ||
          !setequal(rownames(pattern), names(data))) {
      .dmar_refuse_argument(
        "Supply finite pattern loadings named by the analyzed items.",
        arg = "pattern"
      )
    }
    out$complexity <- unname(.efa_complexity(pattern[out$item, , drop = FALSE]))
  }
  attr(out, "sample_basis") <- list(
    missing = "listwise", n_input = n_input,
    n_used = nrow(data)
  )
  .as_dmar_tbl(out)
}
