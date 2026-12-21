#' Estimated Marginal Means From a Retained ANCOVA Fit
#'
#' @param object A result from \code{\link{ancova}} computed with
#'   \code{retain_fit = TRUE}, or a single-response Gaussian lm or
#'   single-stratum aov fit.
#' @param specs Specifications for \code{emmeans::emmeans()}.
#' @param ... Additional arguments for \code{emmeans::emmeans()}, including
#'   target-grid weights. These control the requested emmeans analysis.
#' @return The object returned by the optional package \pkg{emmeans}.
#' @details The example requires the suggested package \pkg{emmeans}.
#' @examples
#' fit <- ancova(iris, "Sepal.Length", "Species", "Petal.Width",
#'   retain_fit = TRUE
#' )
#' dmar_emmeans(fit, ~Species)
#' @export
dmar_emmeans <- function(object, specs, ...) {
  if (inherits(object, "dmar_tbl")) {
    object <- attr(.dmar_verified_result(object), "retained_fit", exact = TRUE)
    if (is.null(object)) {
      .dmar_refuse_argument(
        "Use the original lm fit or run ancova with retain_fit = TRUE.",
        arg = "object"
      )
    }
  }
  if (!inherits(object, "lm") || inherits(object, c("mlm", "glm", "aovlist"))) {
    .dmar_refuse_argument(
      "Supply a single-response lm or an ANCOVA with a retained fit.",
      arg = "object"
    )
  }
  if (!requireNamespace("emmeans", quietly = TRUE)) {
    .dmar_refuse("Install the optional emmeans package for this adapter.",
      "package_required",
      package = "emmeans"
    )
  }
  emmeans::emmeans(object, specs, ...)
}
