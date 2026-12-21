#' Inspect Local SEM Residuals and Prespecified Omitted Paths
#'
#' Reports pairwise residuals with uncertainty. Supply candidate loadings,
#' regressions or residual covariances to request a modification index and
#' expected parameter change for each proposed path.
#'
#' @param fit Admissible, single-group, single-level continuous lavaan ML fit
#'   of complete independent cases or a covariance matrix. The residuals
#'   use the same domain as \code{\link{sem_residual_fit}}.
#' @param candidates Optional data frame with \code{lhs}, \code{op} and
#'   \code{rhs}, identifying distinct paths fixed at zero for scientific
#'   reasons. Operators are \code{"=~"}, \code{"~"} and \code{"~~"}.
#'   Candidate score tests require ordinary normal-theory ML and an
#'   unconstrained interior solution. Omit this argument for residuals alone.
#' @param conf_level Confidence level of each two-sided residual interval.
#' @details The residual is observed minus implied covariance divided by the
#'   product of the observed standard deviations (Bentler scaling). Its
#'   standard error uses lavaan's unstructured H1 covariance. Limits are
#'   pointwise normal intervals. Cells with zero or unavailable standard
#'   errors retain their estimated residual and have no interval or test.
#'   Residual p-values receive a Holm adjustment across all off-diagonal
#'   pairs. The candidate score tests receive a separate Holm adjustment
#'   across the prespecified candidates.
#'
#'   A one-degree-of-freedom modification index tests a single path fixed
#'   at zero. The expected parameter change is a one-step prediction of the
#'   change on freeing that path. \code{sepc_all} expresses it on the fully
#'   standardized scale. The asymptotic tests require regular identification
#'   and an interior null. Variance components on a boundary, equality and
#'   inequality restrictions, and paths chosen after inspecting the output
#'   require different inference. No path is added or refitted.
#' @return A named list with \code{residuals}, \code{candidates}, and the
#'   nominal \code{conf_level}. Residuals are given in the observed variable
#'   order. Candidates retain the supplied order.
#' @references Maydeu-Olivares, A. (2017). Maximum likelihood estimation of
#'   structural equation models for continuous data: Standard errors and
#'   goodness of fit. \emph{Structural Equation Modeling, 24}, 383--394.
#'   \doi{10.1080/10705511.2016.1269606}
#' @examples
#' fit <- lavaan::cfa("visual =~ x1 + x2 + x3
#'                     speed =~ x7 + x8 + x9",
#'                    data = lavaan::HolzingerSwineford1939)
#' paths <- data.frame(lhs = "visual", op = "=~", rhs = "x9")
#' out <- sem_local_fit(fit, paths)
#' out$candidates
#' @export
sem_local_fit <- function(fit, candidates = NULL, conf_level = 0.95) {
  options <- .sem_residual_scope(fit, "sem_local_fit")
  .sem_probability(conf_level, "conf_level")
  r <- lavaan::lavResiduals(fit, type = "cor.bentler", summary = FALSE,
                            se = TRUE, zstat = TRUE, h1_acov = "unstructured")
  cov <- r[["cov"]]
  index <- which(lower.tri(cov), arr.ind = TRUE)
  value <- cov[index]
  se <- r[["cov.se"]][index]
  if (length(se) != length(value)) {
    .dmar_refuse("lavaan returned no residual standard errors for this fit.",
                 "computation_failed")
  }
  se[!is.finite(se) | se <= 0] <- NA_real_
  z <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)
  p <- 2*stats::pnorm(-abs(value/se))
  residuals <- data.frame(
    lhs = colnames(cov)[index[, 2L]], rhs = rownames(cov)[index[, 1L]],
    residual = value, se = se, ci_lower = value - z*se,
    ci_upper = value + z*se, p_value = p,
    p_holm = stats::p.adjust(p, "holm", n = length(p))
  )
  paths <- NULL
  if (!is.null(candidates)) {
    paths <- .sem_candidate_diagnostics(fit, options, candidates)
  }
  list(residuals = residuals, candidates = paths, conf_level = conf_level)
}

.sem_candidate_diagnostics <- function(fit, options, candidates) {
  columns <- c("lhs", "op", "rhs")
  if (!is.data.frame(candidates) || !all(columns %in% names(candidates)) ||
        !nrow(candidates)) {
    .dmar_refuse_argument("Supply candidate paths in columns lhs, op and rhs.",
                          arg = "candidates")
  }
  key <- function(x) {
    lhs <- as.character(x[["lhs"]])
    rhs <- as.character(x[["rhs"]])
    cov <- x[["op"]] == "~~"
    paste(ifelse(cov, pmin(lhs, rhs), lhs), x[["op"]],
          ifelse(cov, pmax(lhs, rhs), rhs), sep = "\r")
  }
  ids <- key(candidates)
  if (anyNA(candidates[columns]) ||
        any(!candidates$op %in% c("=~", "~", "~~")) ||
        any(candidates$lhs == candidates$rhs) || anyDuplicated(ids)) {
    .dmar_refuse_argument(
      "Supply distinct paths between different variables using =~, ~, or ~~.",
      arg = "candidates"
    )
  }
  pt <- lavaan::parTable(fit)
  if (!identical(options[["estimator.orig"]], "ML") ||
        any(pt$op %in% c("==", ">", "<")) ||
        anyDuplicated(pt$free[pt$free > 0L]) ||
        any(pt$lhs == pt$rhs & pt$op == "~~" & pt$est <= 0)) {
    .dmar_refuse_argument(
      c("Candidate score tests require an unconstrained, interior ",
        "normal-theory ML fit."),
      arg = "fit"
    )
  }
  fixed_or_free <- pt$free > 0L | (pt$free == 0L & pt$est != 0)
  if (any(ids %in% key(pt[fixed_or_free, ]))) {
    .dmar_refuse_argument("A candidate must be a path fixed at zero.",
                          arg = "candidates")
  }
  mi <- lavaan::modificationIndices(fit)
  selected <- match(ids, key(mi))
  if (anyNA(selected)) {
    .dmar_refuse_argument(
      "lavaan cannot supply an identifiable score test for every candidate.",
      arg = "candidates"
    )
  }
  m <- mi[selected, , drop = FALSE]
  p <- stats::pchisq(m$mi, df = 1, lower.tail = FALSE)
  data.frame(
    candidates[columns], mi = m$mi, epc = m$epc, sepc_all = m$sepc.all,
    p_value = p, p_holm = stats::p.adjust(p, "holm"), row.names = NULL
  )
}
