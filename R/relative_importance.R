#' Allocate Multiple R Squared to Individual Predictors
#'
#' Compute general dominance weights or Johnson's relative weights for an
#' unweighted linear regression of a continuous outcome with an intercept.
#' @param data Data frame of independent cases.
#' @param outcome Name of the numeric outcome column.
#' @param predictors Unique names of numeric predictor columns. All subset
#'   calculations use the same cases complete on the selected variables.
#' @param method General dominance averages the increase in R squared from
#'   adding each predictor over all orders of entry. Johnson's method uses
#'   the symmetric square root of the predictor correlation matrix.
#' @param ci_method Point estimates alone or pointwise case-bootstrap
#'   percentile intervals.
#' @param B Number of attempted bootstrap resamples.
#' @param conf_level Nominal interval level.
#' @param progress Optional bootstrap callback accepting attempted and total.
#' @param seed Optional seed preserving the caller's random-number stream.
#' @details Each column receives a nonnegative share of the observed R squared.
#'   Individual weights are not unique causal effects. General dominance
#'   enumerates all subsets, so computation grows exponentially. This
#'   implementation supports up to 16 predictors for general dominance.
#'   Rank-deficient bootstrap samples are counted and excluded jointly.
#' @return One row per predictor giving its contribution on the R-squared
#'   scale and interval limits. Attributes include the full R squared,
#'   rows used, method and bootstrap diagnostics.
#' @references Budescu, D. V. (1993). Dominance analysis: A new approach
#'   to the problem of relative importance of predictors in multiple regression.
#'   \emph{Psychological Bulletin, 114}(3), 542--551.
#'   \doi{10.1037/0033-2909.114.3.542}
#'
#'   Johnson, J. W. (2000). A heuristic method for estimating the relative
#'   weight of predictor variables in multiple regression.
#'   \emph{Multivariate Behavioral Research, 35}(1), 1--19.
#'   \doi{10.1207/S15327906MBR3501_1}
#' @examples
#' relative_importance(mtcars, "mpg", c("wt", "hp", "disp"))
#' @export
relative_importance <- function(data, outcome, predictors,
                                method = c("dominance", "johnson"),
                                ci_method = c("none", "percentile"), B = 1000L,
                                conf_level = 0.95, progress = NULL,
                                seed = NULL) {
  if (!missing(method)) .dmar_check_method(method, "method")
  if (!missing(ci_method)) .dmar_check_method(ci_method, "ci_method")
  method <- match.arg(method)
  ci_method <- match.arg(ci_method)
  .dmar_check_conf_level(conf_level)
  if (ci_method == "percentile") {
    tail <- (1 - conf_level)/2
    B <- .dmar_check_B(B, tail = tail, conf_level = conf_level)
  }
  progress <- .check_progress(progress)
  if (!is.data.frame(data) || anyDuplicated(names(data)) || !is.character(
    outcome
  ) ||
    length(outcome) != 1L || !is.character(predictors) || !length(predictors) ||
    anyNA(c(outcome, predictors)) || anyDuplicated(c(outcome, predictors)) ||
    any(!c(outcome, predictors) %in% names(data))) {
    .dmar_refuse_argument(
      "Supply distinct named predictor and outcome columns.",
      arg = "predictors"
    )
  }
  if (method == "dominance" && length(predictors) > 16L) {
    .dmar_refuse_argument(
      "Exact general dominance enumerates up to 16 predictors.",
      arg = "predictors"
    )
  }
  d <- data[c(predictors, outcome)]
  valid <- function(x) {
    is.numeric(x) && !is.complex(x) && is.null(dim(
      x
    )) && !any(is.infinite(x))
  }
  if (!all(vapply(d, valid, logical(1)))) {
    .dmar_refuse_argument(
      "Selected columns require finite numeric observations or missing values.",
      arg = "data"
    )
  }
  rows <- which(stats::complete.cases(d))
  d <- as.matrix(d[rows, , drop = FALSE])
  p <- length(predictors)
  stat <- function(x) {
    if (nrow(x) <= p + 1L || any(apply(x, 2L, stats::sd) == 0)) {
      return(rep(NA_real_, p))
    }
    corr <- stats::cor(x)
    ids <- seq_len(p)
    C <- corr[ids, ids, drop = FALSE]
    r <- corr[ids, p + 1L]
    dec <- eigen(C, symmetric = TRUE)
    if (min(dec$values) < p*.Machine$double.eps*max(dec$values)) {
      return(rep(NA_real_, p))
    }
    if (method == "johnson") {
      L <- tcrossprod(
        sweep(dec$vectors, 2L, sqrt(dec$values), "*"),
        dec$vectors
      )
      b <- solve(L, r)
      return(drop((L^2) %*% (b^2)))
    }
    bits <- 2L^(ids - 1L)
    mask <- 0:(2L^p - 1L)
    r2 <- numeric(length(mask))
    size <- integer(length(mask))
    for (m in mask[-1L]) {
      keep <- bitwAnd(as.integer(m), as.integer(bits)) != 0L
      size[m + 1L] <- sum(keep)
      r2[m + 1L] <- sum(r[keep]*solve(C[keep, keep, drop = FALSE], r[keep]))
    }
    vapply(bits, function(bit) {
      prior <- mask[bitwAnd(as.integer(mask), as.integer(bit)) == 0L]
      inc <- r2[prior + bit + 1L] - r2[prior + 1L]
      sum(inc/(p*choose(p - 1L, size[prior + 1L])))
    }, numeric(1))
  }
  estimate <- stat(d)
  if (any(!is.finite(estimate))) {
    .dmar_refuse_argument(
      base::c(
        "The complete-case model must have independent predictors, ",
        "variable scores and residual degrees of freedom."
      ),
      arg = "data"
    )
  }
  out <- data.frame(
    predictor = predictors, estimate = unname(estimate),
    ci_lower = NA_real_, ci_upper = NA_real_
  )
  if (ci_method == "percentile") {
    .dmar_local_seed(seed)
    draws <- matrix(NA_real_, B, p)
    for (b in seq_len(B)) {
      draws[b, ] <- stat(d[sample.int(nrow(d), replace = TRUE), , drop = FALSE])
      .boot_progress(progress, b, B)
    }
    ok <- stats::complete.cases(draws)
    verdict <- .dmar_boot_settle(B, sum(ok),
      tail = tail, conf_level = conf_level,
      fun = "relative_importance", quantity = "predictor weights",
      dropped_because = "did not give an estimable full model"
    )
    if (verdict$formed) {
      limits <- apply(draws[ok, , drop = FALSE], 2L, stats::quantile,
        probs = c(tail, 1 - tail), names = FALSE
      )
      out$ci_lower <- limits[1L, ]
      out$ci_upper <- limits[2L, ]
    }
    out <- .dmar_boot_attrs(out, verdict)
  }
  attr(out, "rows_used") <- rows
  attr(out, "R_squared") <- sum(estimate)
  attr(out, "method") <- method
  .as_dmar_tbl(out, conf_level = if (ci_method == "percentile") conf_level else
                 NULL)
}
