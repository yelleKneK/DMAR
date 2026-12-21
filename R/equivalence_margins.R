#' Evaluate Several Prespecified Equivalence or Noninferiority Margins
#'
#' @param analysis A DMAR equivalence function, such as
#'   \code{\link{equivalence_c}}, \code{\link{equivalence_smd}},
#'   \code{\link{equivalence_r}}, \code{\link{equivalence_proportion_paired}},
#'   or \code{\link{equivalence_rmsea}}.
#' @param margins A data frame with a unique nonmissing \code{margin_id}
#'   and one or more argument columns for the chosen function's margins.
#'   Cells with \code{NA} omit that margin for that row. Each row needs
#'   at least one finite bound. The scalar analysis determines whether a
#'   one-margin call tests equivalence or noninferiority.
#' @param ... Named common arguments for the chosen analysis.
#' @return A fitted table retaining the scalar analysis's rows, with
#'   the margin identifier on each row and its verdict where available.
#'   Each margin is a separate prespecified analysis. Intervals and
#'   p-values have the scalar analysis's marginal interpretation.
#' @examples
#' margins <- data.frame(
#'   margin_id = c("small", "large"),
#'   contrast_upper = c(.25, .50)
#' )
#' equivalence_margins(equivalence_c, margins,
#'   contrast = .08,
#'   se = .08, df_error = 70
#' )
#' @export
equivalence_margins <- function(analysis, margins, ...) {
  if (!is.function(analysis) || !is.data.frame(margins) || !nrow(margins) ||
        !"margin_id" %in% names(margins) || anyNA(margins$margin_id) ||
        any(!nzchar(as.character(margins$margin_id))) ||
        anyDuplicated(margins$margin_id) || anyDuplicated(names(margins))) {
    .dmar_refuse_argument(
      "Supply an analysis and distinct nonmissing margin IDs.",
      arg = c("analysis", "margins")
    )
  }
  allowed <- grep("_lower$|_upper$|^rmsea_bound$", names(formals(analysis)),
    value = TRUE
  )
  cols <- setdiff(names(margins), "margin_id")
  if (!length(cols) || !all(cols %in% allowed) ||
        !all(vapply(margins[cols], is.numeric, TRUE)) ||
        any(vapply(margins[cols], function(v) any(is.infinite(v)), TRUE)) ||
        any(!rowSums(!is.na(margins[cols])))) {
    .dmar_refuse_argument("Supply a finite named margin for each row.",
      arg = "margins"
    )
  }
  common <- list(...)
  if (length(common) && (is.null(names(common)) || any(!nzchar(names(
    common
  ))) ||
    anyDuplicated(names(common)) || any(names(common) %in% allowed))) {
    .dmar_refuse_argument(
      "Put the margins in the table and name all common arguments.",
      arg = "..."
    )
  }
  pieces <- lapply(seq_len(nrow(margins)), function(i) {
    bounds <- as.list(margins[i, cols, drop = FALSE])
    fit <- do.call(analysis, c(common, bounds[!vapply(bounds, is.na, TRUE)]))
    if (!inherits(fit, "dmar_tbl") || !all(c("term", "value") %in% names(
      fit
    ))) {
      .dmar_refuse_argument(
        "Use a DMAR equivalence analysis with term/value output.",
        arg = "analysis"
      )
    }
    verdict <- attr(fit, "verdict", exact = TRUE)
    out <- as.data.frame(fit)
    out$result_id <- NULL
    data.frame(
      margin_id = margins$margin_id[i],
      verdict = if (is.null(verdict)) NA_character_ else verdict, out
    )
  })
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  .as_dmar_tbl(out, conf_level = unique(out$conf_level))
}
