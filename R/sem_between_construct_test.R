#' Test Between-Construct Restrictions in a Correlated Factor Model
#'
#' Compares a correlated simple-structure CFA with a reference covariance
#' model that retains the one-factor structure inside every block and frees
#' every cross-block observed covariance. The likelihood ratio tests the
#' additional restrictions on associations between blocks.
#'
#' @inheritParams fa_compare_loadings
#' @details Uses ordinary normal-theory ML and independent cases complete
#' on all selected continuous indicators. The reference uses orthogonal
#' latent blocks and one unrestricted nuisance coefficient per cross-block
#' item pair. These coefficients parameterize the observed cross-block
#' covariances. They have no interpretation as a covariance matrix of
#' measurement errors. That nuisance matrix can consequently be indefinite.
#' The implied observed covariance must remain positive definite, and the
#' within-block residual variances and latent variances must be positive.
#' Both fits must converge and have full-rank local Jacobians.
#'
#' For \eqn{k} factors with \eqn{p_i} indicators each, the df contrast is
#' \eqn{\sum_{i<j}p_i p_j-k(k-1)/2}. It is distinct from the sum of the
#' separate one-factor chi-squares. The test is asymptotic and presumes
#' regular identification, normally distributed observations and a
#' correctly specified joint model under the null. A small p-value
#' cannot identify a particular item or cross-loading.
#' @return A table with the likelihood-ratio \code{statistic}, \code{df},
#'   \code{p_value} and \code{N}. Attributes retain both fitted models,
#'   original complete-case indices, fit statistics and reference diagnostics.
#' @examples
#' blocks <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6),
#'                speed = paste0("x", 7:9))
#' sem_between_construct_test(lavaan::HolzingerSwineford1939, blocks)
#' @export
sem_between_construct_test <- function(data, factors) {
  .fa_require_lavaan()
  input <- .compare_loading_inputs(data, factors)
  mm <- vapply(names(factors), function(k) {
    paste(k, "=~", paste(factors[[k]], collapse = " + "))
  }, character(1))
  pairs <- utils::combn(seq_along(factors), 2L)
  cross <- lapply(seq_len(ncol(pairs)), function(p) {
    a <- factors[[pairs[1L, p]]]
    b <- factors[[pairs[2L, p]]]
    paste(a, "~~", paste(b, collapse = " + "))
  })
  joint <- .lavaan_no_correlation_note(lavaan::cfa(
    paste(mm, collapse = "\n"), data = input$data,
    std.lv = TRUE, meanstructure = FALSE
  ))
  .sem_fit_check(joint)
  reference <- withCallingHandlers(.lavaan_no_correlation_note(lavaan::cfa(
    paste(c(mm, unlist(cross)), collapse = "\n"), data = input$data,
    std.lv = TRUE, orthogonal = TRUE, meanstructure = FALSE
  )), warning = function(w) {
    # This is an unrestricted nuisance matrix across blocks. The conditions
    # on the within-block residuals and implied covariance are checked below.
    msg <- conditionMessage(w)
    if (grepl("theta", msg, fixed = TRUE) &&
          grepl("not positive definite", msg, fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
  if (!isTRUE(lavaan::lavInspect(reference, "converged"))) {
    .dmar_refuse("The block reference failed to converge.", "not_converged")
  }
  for (fit in list(joint, reference)) {
    delta <- lavaan::lavInspect(fit, "delta")
    if (any(!is.finite(delta)) || qr(delta)$rank != ncol(delta)) {
      .dmar_refuse("A fitted covariance model is locally rank deficient.",
                   "computation_failed")
    }
  }
  theta <- lavaan::lavInspect(reference, "theta")
  implied <- lavaan::lavInspect(reference, "cov.ov")
  pd <- tryCatch(chol(implied), error = function(e) NULL)
  if (any(diag(theta) <= 0) ||
        any(diag(lavaan::lavInspect(joint, "theta")) <= 0) || is.null(pd)) {
    .dmar_refuse(
      "A block model has an inadmissible variance or observed covariance.",
      "inadmissible"
    )
  }
  details <- vapply(list(joint = joint, reference = reference), function(x) {
    lavaan::fitMeasures(x, c("chisq", "df"))
  }, numeric(2L))
  df <- details["df", "joint"] - details["df", "reference"]
  expected <- sum(lengths(factors)[pairs[1L, ]]*lengths(factors)[pairs[2L, ]]) -
    ncol(pairs)
  statistic <- details["chisq", "joint"] - details["chisq", "reference"]
  if (df != expected || !is.finite(statistic) || statistic < -1e-6) {
    .dmar_refuse("The nested covariance fits disagree with the expected test.",
                 "computation_failed")
  }
  statistic <- unname(max(0, statistic))
  out <- data.frame(term = "between_construct_restrictions",
                    statistic = statistic, df = unname(df),
                    p_value = stats::pchisq(statistic, df, lower.tail = FALSE),
                    N = nrow(input$data))
  attr(out, "fits") <- list(joint = joint, reference = reference)
  attr(out, "fit_statistics") <- details
  attr(out, "rows_used") <- input$rows
  attr(out, "reference_theta_min_eigenvalue") <-
    min(eigen(theta, symmetric = TRUE, only.values = TRUE)$values)
  .as_dmar_tbl(out, p_terms = "p_value")
}
