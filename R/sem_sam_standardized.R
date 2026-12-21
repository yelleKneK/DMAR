#' Standardized Local SAM Regression Coefficients
#'
#' Estimates the standardized slopes for a latent outcome regressed on one
#' or two latent predictors. The optional case bootstrap estimates both the
#' measurement and structural models again and recomputes the standardizing
#' variances on every draw.
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @inheritParams fa_compare_loadings
#' @param outcome Name of the outcome factor in \code{factors}. The other
#'   one or two factors are its predictors and may be correlated.
#' @param ci_method Use \code{"none"} for estimates or
#'   \code{"percentile"} for pointwise case-bootstrap intervals.
#' @details The procedure uses local ML SAM and complete, independent,
#'   continuous observations with disjoint first-order blocks. Fully
#'   standardized coefficients use the total variance of each construct.
#'   The same sampled rows enter every block and the structural fit.
#'   Only proper, converged draws contribute to intervals.
#'
#'   In a simulation with three indicators per factor, two predictors and
#'   400 cases, nominal 95% slope intervals covered 94.0% to 97.3% with
#'   normal observations and 92.3% to 95.3% with skewed observations (300
#'   data sets per design, 399 draws). The reported rate varied by design.
#'   Percentile intervals for latent R-squared exclude zero even when its
#'   population value is zero. This function reports slopes.
#' @return A table with outcome, predictor, fully standardized estimate
#'   and optional confidence limits. Attributes \code{bootstrap} and
#'   \code{draws} record attempts, usable fits, failures with reasons and
#'   the standardized estimates for each attempted draw.
#' @seealso \code{\link{sem_sam}}, \code{\link{sem_sam_correlations}}
#' @examples
#' blocks <- list(v = paste0("x", 1:3), t = paste0("x", 4:6),
#'                s = paste0("x", 7:9))
#' sem_sam_standardized(lavaan::HolzingerSwineford1939, blocks, "s")
#' @export
sem_sam_standardized <- function(data, factors, outcome,
                                 ci_method = c("none", "percentile"),
                                 B = 1000L, conf_level = 0.95, seed = NULL,
                                 progress = NULL) {
  .fa_require_lavaan()
  input <- .compare_loading_inputs(data, factors)
  if (length(factors) > 3L || !is.character(outcome) || length(outcome) != 1L ||
        is.na(outcome) || !outcome %in% names(factors)) {
    .dmar_refuse_argument("Supply one outcome and one or two predictors.",
                          arg = c("outcome", "factors"))
  }
  if (length(input$rows) != nrow(data)) {
    .dmar_refuse_argument("This SAM bootstrap requires complete data.",
                          arg = "data")
  }
  if (!missing(ci_method)) .dmar_check_method(ci_method, "ci_method")
  ci_method <- match.arg(ci_method)
  .dmar_check_conf_level(conf_level)
  tail <- (1 - conf_level)/2
  attempts <- if (ci_method == "percentile") {
    .dmar_check_B(B, tail = tail, conf_level = conf_level)
  } else {
    0L
  }
  .dmar_local_seed(seed)
  progress <- .check_progress(progress)
  predictors <- setdiff(names(factors), outcome)
  mm <- vapply(names(factors), function(k) {
    paste(k, "=~", paste(factors[[k]], collapse = " + "))
  }, character(1L))
  reg <- paste(outcome, "~", paste(predictors, collapse = " + "))
  model <- paste(c(mm, reg), collapse = "\n")
  estimate <- function(d) {
    fit <- attr(sem_sam(model, d), "fit")
    std <- lavaan::standardizedSolution(fit, se = FALSE, zstat = FALSE,
                                        pvalue = FALSE, ci = FALSE)
    slopes <- std[std$op == "~" & std$lhs == outcome, ]
    value <- slopes$est.std[match(predictors, slopes$rhs)]
    if (any(!is.finite(value))) {
      .dmar_refuse("The standardized slopes are unavailable.",
                   "computation_failed")
    }
    value
  }
  d <- input$data
  out <- data.frame(outcome = outcome, predictor = predictors,
                    estimate = estimate(d), ci_lower = NA_real_,
                    ci_upper = NA_real_)
  draws <- matrix(NA_real_, attempts, length(predictors),
                  dimnames = list(NULL, predictors))
  failures <- rep(NA_character_, attempts)
  for (b in seq_len(attempts)) {
    rows <- sample.int(nrow(d), replace = TRUE)
    value <- tryCatch(suppressWarnings(estimate(d[rows, , drop = FALSE])),
                      error = identity)
    if (inherits(value, "error")) {
      failures[b] <- conditionMessage(value)
    } else {
      draws[b, ] <- value
    }
    .boot_progress(progress, b, attempts)
  }
  keep <- is.na(failures)
  if (attempts) {
    verdict <- .dmar_boot_settle(
      attempts, sum(keep), tail = tail, conf_level = conf_level,
      fun = "sem_sam_standardized", quantity = "the standardized slope",
      dropped_because = "did not yield all admissible standardized slopes"
    )
    if (verdict$formed) {
      limits <- apply(draws[keep, , drop = FALSE], 2L, stats::quantile,
                      probs = c(tail, 1 - tail), names = FALSE)
      out$ci_lower <- limits[1L, ]
      out$ci_upper <- limits[2L, ]
    }
  }
  bad <- which(!keep)
  if (attempts) {
    attr(out, "bootstrap") <- list(
      B = attempts, B_used = sum(keep), n_dropped = length(bad),
      B_required = verdict$B_required,
      attempted = attempts, returned = sum(keep), usable = sum(keep),
      failed = length(bad), reasons = c(error = length(bad), non_finite = 0L),
      error_messages = table(failures[bad]), bootstrap_status = verdict$status,
      required = verdict$B_required, require_half = TRUE,
      failures = data.frame(attempt = bad, reason = failures[bad])
    )
  }
  attr(out, "draws") <- draws
  .as_dmar_tbl(out, conf_level = if (attempts) conf_level else NULL)
}
