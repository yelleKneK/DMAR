#' Screen a Fitted Model for Unrestricted Normal Moments
#'
#' Check the unrestricted normal model (H1) used by the FIML or two-stage
#' analysis of continuous variables. Uses the same observed-data and
#' auxiliary-row checks as \code{\link{sem_fit_measures}}. No fit indices or
#' their confidence limits are computed. A passed screen is a statement
#' about the checks performed. It does not establish that the maximum
#' exists, is unique, or was reached. With fixed predictors the screen
#' covers response variables only.
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param fit A converged, admissible frequentist \pkg{lavaan} fit.
#' @return A one-row \code{\link{dmar_tbl}}. \code{eligible} is logical
#'   for a supported screen and \code{NA} when the screen does not apply.
#'   \code{reason} is \code{"passed_screen"}, \code{"h1_unavailable"},
#'   \code{"two_stage_rows_unavailable"} or \code{"not_applicable"}.
#'   \code{message} explains the classification. The two unavailable reasons
#'   correspond to the refusal codes of \code{sem_fit_measures()}.
#' @examples
#' fit <- lavaan::cfa("visual =~ x1 + x2 + x3",
#'   data = lavaan::HolzingerSwineford1939, missing = "ml"
#' )
#' sem_h1_eligibility(fit)
#' @export
sem_h1_eligibility <- function(fit) {
  if (!inherits(fit, "lavaan") || inherits(fit, "blavaan")) {
    .dmar_refuse_argument("'fit' must be a frequentist lavaan model.",
      arg = "fit"
    )
  }
  answer <- tryCatch(.sem_h1_screen(fit),
    dmar_h1_unavailable = identity,
    dmar_two_stage_rows_unavailable = identity
  )
  if (inherits(answer, "condition")) {
    eligible <- FALSE
    reason <- answer[["code"]]
    message <- conditionMessage(answer)
  } else {
    missing <- answer[["options"]][["missing"]]
    supported <- missing %in% c(
      "ml", "ml.x", "two.stage",
      "robust.two.stage"
    ) &&
      !length(lavaan::lavNames(fit, "ov.ord")) &&
      !is.null(lavaan::lavInspect(fit, "data")) &&
      lavaan::lavInspect(fit, "nlevels") == 1L
    eligible <- if (supported) TRUE else NA
    reason <- if (supported) "passed_screen" else "not_applicable"
    message <- if (supported) {
      "The observed-data screen found no obstacle to unrestricted moments."
    } else {
      base::paste0(
        "The screen applies to single-level raw continuous FIML or ",
        "two-stage fits."
      )
    }
  }
  .as_dmar_tbl(data.frame(
    term = "unrestricted_h1", eligible = eligible,
    reason = reason, message = message
  ))
}

# Shared with the full fit-measure calculation to preserve its typed
# refusals and the exact all-row fit used for two-stage designs.
.sem_h1_screen <- function(fit) {
  options <- .sem_fit_check(fit)
  ts_rows <- .ts_all_rows(fit)
  if (isTRUE(ts_rows[["extra"]] > 0L)) {
    if (!isTRUE(ts_rows[["corrected"]])) {
      .dmar_refuse(
        c(
          "Two-stage fit measures require the same all-row sample ",
          "as the first-stage moments; the auxiliary-only case ",
          "correction could not be computed. Retain FIML or refit ",
          "a supported two-stage model."
        ),
        "two_stage_rows_unavailable",
        rows = ts_rows[c("read", "nobs", "extra")]
      )
    }
    fit <- ts_rows[["fit"]]
    options <- .sem_fit_check(fit)
  }
  h1_diagnostic <- .fiml_fit_h1_diagnostic(fit)
  if (!is.null(h1_diagnostic)) {
    .dmar_refuse(
      c(
        "Fit indices requiring the unrestricted H1 model are ",
        "unavailable. ", h1_diagnostic, " The constrained model's ",
        "parameter estimates and H0-based standard errors may still ",
        "be usable; inspect those separately rather than reporting ",
        "these fit indices."
      ),
      "h1_unavailable",
      diagnostic = h1_diagnostic
    )
  }

  list(fit = fit, options = options, rows = ts_rows)
}
