#' Local SAM Correlations Among Constructs and Observed Criteria
#'
#' Fits one measurement block per factor, fixes each observed criterion's
#' measurement error to zero, and estimates all variances and covariances
#' in a saturated structural model. The resulting correlations describe
#' associations among the factors and the criteria on their observed scales.
#'
#' @param data Data frame of complete continuous observations on selected
#'   variables. Cases with missing selected variables are refused.
#' @param factors Named list of at least two disjoint factor item sets,
#'   each containing at least three items. The first listed item is the
#'   marker specifying the positive factor direction.
#' @param criteria Optional character vector of distinct observed criteria
#'   or covariates. Their observed scales enter without correction for
#'   measurement error. Omit this argument to compare factors alone.
#' @inheritParams sem_sam
#' @details The method is the complete-data local SAM in
#'   \code{\link{sem_sam}}. The delta method for each correlation uses
#'   its covariance and both marginal variances from the structural step
#'   and their joint two-step sampling covariance. This parameterization
#'   avoids requiring covariance cells connecting the two stages.
#'   Confidence limits use the Fisher transformation and are pointwise.
#' @return A data frame with \code{lhs}, \code{rhs}, \code{estimate},
#'   \code{se} on the correlation scale, and \code{ci_lower} and
#'   \code{ci_upper}. Attributes retain the structural correlation matrix,
#'   the underlying fit, and the requested SAM estimation method.
#' @examples
#' blocks <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6))
#' sem_sam_correlations(lavaan::HolzingerSwineford1939, blocks, "ageyr")
#' @export
sem_sam_correlations <- function(data, factors, criteria = character(),
                                 estimator = "ML", conf_level = 0.95,
                                 gamma_unbiased = TRUE) {
  input <- .compare_loading_inputs(data, factors)
  if (length(input$rows) != nrow(data)) {
    .dmar_refuse_argument("Local SAM requires complete selected indicators.",
                          arg = "data")
  }
  if (!is.character(criteria) || anyNA(criteria) ||
        anyDuplicated(criteria) || any(!criteria %in% names(data)) ||
        any(criteria %in% c(input$items, names(factors))) ||
        any(make.names(criteria) != criteria)) {
    .dmar_refuse_argument(
      "Use distinct, syntactic observed criterion names outside the item sets.",
      arg = "criteria"
    )
  }
  labels <- c(names(factors), criteria)
  mm <- vapply(names(factors), function(k) {
    paste(k, "=~", paste(factors[[k]], collapse = " + "))
  }, character(1))
  pairs <- utils::combn(labels, 2L)
  model <- paste(c(mm, paste(pairs[1L, ], "~~", pairs[2L, ])), collapse = "\n")
  sam <- sem_sam(model, data, estimator = estimator, conf_level = conf_level,
                 gamma_unbiased = gamma_unbiased)
  fit <- attr(sam, "fit")
  pt <- lavaan::parTable(fit)
  V <- lavaan::lavInspect(fit, "vcov")
  # Every requested moment is a free second-stage parameter.
  cov_id <- function(a, b) {
    which(pt$op == "~~" & ((pt$lhs == a & pt$rhs == b) |
                             (pt$lhs == b & pt$rhs == a)))
  }
  get_pair <- function(a, b) {
    pos <- c(cov_id(a, b), cov_id(a, a), cov_id(b, b))
    if (length(pos) != 3L || any(pt$free[pos] < 1L)) {
      .dmar_refuse("A structural moment has no free covariance estimate.",
                   "computation_failed")
    }
    moment <- pt$est[pos]
    den <- sqrt(moment[2]*moment[3])
    r <- moment[1]/den
    gradient <- c(1/den, -r/(2*moment[2]), -r/(2*moment[3]))
    v <- drop(gradient %*% V[pt$free[pos], pt$free[pos]] %*% gradient)
    if (!is.finite(r) || abs(r) >= 1 || !is.finite(v) || v < 0) {
      .dmar_refuse("A regular two-step correlation interval is unavailable.",
                   "computation_failed")
    }
    se <- sqrt(v)
    h <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)*se/(1 - r^2)
    c(r, se, tanh(atanh(r) - h), tanh(atanh(r) + h))
  }
  values <- vapply(seq_len(ncol(pairs)), function(i) {
    get_pair(pairs[1L, i], pairs[2L, i])
  }, numeric(4L))
  out <- data.frame(lhs = pairs[1L, ], rhs = pairs[2L, ],
                    estimate = values[1L, ], se = values[2L, ],
                    ci_lower = values[3L, ], ci_upper = values[4L, ])
  R <- diag(length(labels))
  dimnames(R) <- list(labels, labels)
  ij <- cbind(match(out$lhs, labels), match(out$rhs, labels))
  R[ij] <- R[ij[, 2:1, drop = FALSE]] <- out$estimate
  attr(out, "correlations") <- R
  attr(out, "fit") <- fit
  attr(out, "method") <- attr(sam, "method")
  .as_dmar_tbl(out, conf_level = conf_level)
}
