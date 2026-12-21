#' Guttman's Lambda Six for a Unit Weighted Sum
#'
#' Estimate Guttman's sixth lower bound using the error remaining after the
#' other items jointly predict each item by linear least squares.
#' @param data Matrix or data frame of item scores with one independent
#'   respondent per row. Supply numeric or logical items in their scored
#'   direction. The analysis uses the rows complete on every selected item.
#' @param S Alternatively, a sample covariance matrix on the same cases for
#'   all entries, with the usual divisor N minus one. Supplying a correlation
#'   matrix estimates reliability for the sum of standardized items.
#' @param N Number of respondents represented by \code{S}.
#' @param ci_method Case-bootstrap percentile interval for raw data by
#'   default, or \code{"none"} for a point estimate. Summary input defaults
#'   to \code{"none"}. Explicit \code{"bca"} requests a bias-corrected
#'   and accelerated interval from raw data.
#' @param conf_level Nominal confidence level, default 0.95.
#' @param B Number of attempted resamples. The default is 2000.
#' @param seed Optional integer seed for a reproducible interval.
#' @param progress Optional callback receiving attempted and total resamples.
#' @details Each item's residual variance is the reciprocal of its matching
#'   diagonal entry in the inverse covariance matrix. Subtracting their sum
#'   divided by the total-score variance from one gives lambda six. The
#'   population lower-bound interpretation assumes mutually uncorrelated
#'   item errors uncorrelated with true scores. Sample estimates can be
#'   negative. A singular or numerically unresolved item correlation matrix
#'   is refused. In small samples, using many predictors can leave too little
#'   item error variance and overestimate the population coefficient.
#'   Case-bootstrap limits are approximate
#'   and can be unstable when many resamples are singular.
#' @return A fitted table containing the coefficient, estimate, interval,
#'   N and item count. The \code{rows_used} attribute identifies complete
#'   raw-data rows. The \code{bootstrap} attribute records resampling
#'   diagnostics when an interval is requested.
#' @references Guttman, L. (1945). A basis for analyzing test-retest
#'   reliability. \emph{Psychometrika, 10}, 255--282.
#'   \doi{10.1007/BF02288892}
#' @seealso \code{\link{reliability_alpha}},
#' \code{\link{reliability_split_half}}
#' @examples
#' reliability_lambda6(USArrests, ci_method = "none")
#' reliability_lambda6(S = cov(USArrests), N = nrow(USArrests))
#' @export
reliability_lambda6 <- function(data = NULL, S = NULL, N = NULL,
                                ci_method = NULL, conf_level = 0.95,
                                B = 2000L, seed = NULL, progress = NULL) {
  score <- function(S) {
    item_var <- diag(S)
    if (any(item_var <= 0)) {
      .dmar_refuse_argument("Every item must vary.", arg = "S")
    }
    correlation <- stats::cov2cor(S)
    if (rcond(correlation) <= .Machine$double.eps*ncol(S)) {
      .dmar_refuse_argument(
        "Lambda six needs a nonsingular item correlation matrix.",
        arg = "S"
      )
    }
    diagonal <- diag(chol2inv(chol(correlation)))
    1 - sum(item_var/diagonal)/sum(S)
  }
  .classical_reliability(
    data, S, N, score, "lambda6", ci_method,
    conf_level, B, seed, progress, "reliability_lambda6"
  )
}

.classical_reliability <- function(data, S, N, score, coefficient, ci_method,
                                   conf_level, B, seed, progress, fun) {
  if (is.null(ci_method)) ci_method <- if (is.null(S)) "percentile" else "none"
  .dmar_check_method(ci_method, "ci_method")
  ci_method <- match.arg(ci_method, c("none", "percentile", "bca"))
  .dmar_check_conf_level(conf_level)
  if (!is.null(S)) {
    if (!is.matrix(S) || !is.numeric(S) || nrow(S) != ncol(S) ||
          any(!is.finite(S)) || !isSymmetric(unname(S))) {
      .dmar_refuse_argument("Supply a finite symmetric covariance matrix.",
        arg = "S"
      )
    }
    if (!is.numeric(N) || length(N) != 1L || !is.finite(N) ||
          N < 2 || N != floor(N)) {
      .dmar_refuse_argument("Supply the whole sample size represented by S.",
        arg = "N"
      )
    }
    if (ci_method != "none") {
      .dmar_refuse_argument("Case-bootstrap intervals require raw item data.",
        arg = "ci_method"
      )
    }
  } else if (!is.null(N)) {
    .dmar_refuse_argument("The complete rows of data supply N.", arg = "N")
  }
  if (ci_method != "none") {
    B <- .dmar_check_B(B,
      kind = if (ci_method == "bca") "bca" else "quantile",
      tail = (1 - conf_level)/2, conf_level = conf_level
    )
  }
  if (!is.null(data)) {
    if (!(is.matrix(data) || is.data.frame(data))) {
      .dmar_refuse_argument("Supply a matrix or data frame of item scores.",
        arg = "data"
      )
    }
    cols <- as.data.frame(data)
    ok <- vapply(cols, function(x) {
      (is.numeric(x) || is.logical(x)) && is.null(dim(x)) && !any(is.infinite(
        x
      ))
    }, logical(1))
    if (!all(ok)) .dmar_refuse_argument(
      "Use finite or missing numeric item scores.",
      arg = "data"
    )
  }
  inp <- .relia_resolve_inputs(data = data, S = S, N = N)
  if (any(!is.finite(inp$S)) || !is.finite(sum(inp$S))) {
    .dmar_refuse_argument(
      "Item covariances overflow. Express all items in smaller common units.",
      arg = c("data", "S")
    )
  }
  if (coefficient == "lambda6" && inp$N <= inp$J) {
    .dmar_refuse_argument(
      "A nonsingular sample covariance needs more cases than items.",
      arg = "N"
    )
  }
  estimate <- score(inp$S)
  ci <- NULL
  lower <- upper <- NA_real_
  if (ci_method != "none") {
    resample <- function(x) {
      covariance <- stats::cov(x)
      .relia_check_composite(covariance)
      score(covariance)
    }
    ci <- .bootstrap_ci(inp$data, resample, B, conf_level, ci_method, seed,
      progress = progress, fun = fun
    )
    lower <- ci$lower
    upper <- ci$upper
  }
  out <- data.frame(
    coefficient = coefficient, estimate = unname(estimate),
    ci_lower = lower, ci_upper = upper, N = inp$N, n_items = inp$J
  )
  attr(out, "bootstrap") <- ci$bootstrap
  attr(out, "rows_used") <- inp$rows
  attr(out, "ci_method") <- ci_method
  .as_dmar_tbl(out, conf_level = if (ci_method != "none") conf_level)
}
