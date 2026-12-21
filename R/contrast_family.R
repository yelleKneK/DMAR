#' Linear Contrasts and Their Joint Test in a Fitted Linear Model
#'
#' @description Test a family of linear combinations of fitted cell or
#'   marginal means, or of the model coefficients. Row tests use Student's
#'   t distribution. An optional joint F test uses the covariance among
#'   the contrasts. Both use the fitted model's residual degrees of freedom.
#' @param model A single-response, single-stratum Gaussian lm or aov fit.
#' @param contrasts Numeric matrix with one contrast per row. With
#'   \code{basis = "means"}, columns follow the rows of
#'   \code{\link{adjusted_means}} at the specified grid. With
#'   \code{basis = "coefficients"} the columns follow \code{coef(model)}.
#'   Named columns are reordered to match the grid labels (for example
#'   \code{"group = A"}) or the coefficient names. A vector gives one row.
#' @param null Hypothesized value, either one value for all rows or one
#'   value per row in row order. The default tests zero.
#' @param basis Whether contrasts weight the means or the coefficients.
#' @inheritParams adjusted_means
#' @param adjust P-value adjustment across the row tests. Bonferroni also
#'   supplies simultaneous intervals. Holm supplies adjusted p-values and
#'   marginal intervals. The joint F test is a single hypothesis.
#' @param joint Include the joint test of all specified restrictions.
#' @details The fitted model determines the covariance of the coefficient
#'   estimates. The contrast covariance is \eqn{L V L'} and an estimable
#'   joint test uses its rank for the numerator degrees of freedom.
#'   Redundant restrictions are permitted when their nulls agree.
#'   Nonestimable contrasts have missing inference and an explicit status.
#'   A joint hypothesis containing such a contrast has no reported test.
#' @return A fitted table with one row per contrast and an optional joint
#'   row. Attributes \code{contrast_covariance} and \code{linear_functions}
#'   carry the covariance and coefficient weights in the reported order.
#' @examples
#' fit <- lm(breaks ~ wool*tension, data = warpbreaks)
#' contrast_family(fit, rbind(L_vs_M = c(1, -1, 0), M_vs_H = c(0, 1, -1)),
#'   by = "tension", adjust = "holm"
#' )
#' @export
contrast_family <- function(model, contrasts, null = 0,
                            basis = c("means", "coefficients"),
                            by = NULL, weights = c("equal", "proportional"),
                            target_proportions = NULL, conf_level = 0.95,
                            adjust = c("none", "holm", "bonferroni"),
                            joint = TRUE) {
  .dmar_check_conf_level(conf_level)
  .dmar_check_flag(joint, "joint")
  basis <- match.arg(basis)
  adjust <- match.arg(adjust)
  if (!inherits(model, "lm") || inherits(model, c("mlm", "glm", "aovlist"))) {
    .dmar_refuse_argument("Supply a single-response lm or single-stratum aov.",
      arg = "model"
    )
  }
  if (!is.null(target_proportions) && !missing(weights)) {
    .dmar_refuse_argument("Supply either weights or target_proportions.",
      arg = c("weights", "target_proportions")
    )
  }
  beta <- stats::coef(model)
  if (basis == "means") {
    weights <- match.arg(weights)
    grid <- .adjusted_grid(model, by, weights, target_proportions)
    columns <- grid$labels
  } else {
    if (!is.null(by) || !is.null(target_proportions) || !missing(weights)) {
      .dmar_refuse_argument("Grid weights and by apply on the means basis.",
        arg = "basis"
      )
    }
    columns <- names(beta)
  }
  if (is.numeric(contrasts) && is.null(dim(contrasts))) {
    contrasts <- matrix(contrasts, 1L, dimnames = list(NULL, names(contrasts)))
  }
  if (!is.matrix(contrasts) || !is.numeric(contrasts) || !nrow(contrasts) ||
        ncol(contrasts) != length(columns) || any(!is.finite(contrasts)) ||
        any(rowSums(abs(contrasts)) == 0)) {
    .dmar_refuse_argument("Supply finite nonzero contrast rows on this basis.",
      arg = "contrasts"
    )
  }
  if (!is.null(colnames(contrasts))) {
    if (!setequal(colnames(contrasts), columns) || anyDuplicated(columns)) {
      .dmar_refuse_argument("Contrast columns must match every basis label.",
        arg = "contrasts"
      )
    }
    contrasts <- contrasts[, columns, drop = FALSE]
  }
  m <- nrow(contrasts)
  if (!is.numeric(null) || !length(null) %in% c(1L, m) || any(!is.finite(
    null
  ))) {
    .dmar_refuse_argument("Use one finite null or one finite null per row.",
      arg = "null"
    )
  }
  null <- rep_len(null, m)
  L <- if (basis == "means") contrasts %*% grid$L else contrasts
  colnames(L) <- names(beta)
  labels <- rownames(L)
  if (is.null(labels)) labels <- paste0("contrast_", seq_len(m))
  if (anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    .dmar_refuse_argument("Supply distinct nonempty contrast labels.",
      arg = "contrasts"
    )
  }
  rownames(L) <- labels
  valid <- .estimable_grid_rows(model, L)
  keep <- !is.na(beta)
  K <- L[, keep, drop = FALSE]
  V <- stats::vcov(model)[keep, keep, drop = FALSE]
  df <- stats::df.residual(model)
  if (df <= 0 || any(!is.finite(V))) {
    .dmar_refuse_argument(
      "A finite coefficient covariance and residual df are required.",
      arg = "model"
    )
  }
  S <- K %*% V %*% t(K)
  est <- drop(K %*% beta[keep])
  se <- sqrt(pmax(0, diag(S)))
  est[!valid] <- se[!valid] <- NA_real_
  statistic <- (est - null)/se
  p <- 2*stats::pt(-abs(statistic), df)
  # Divide the two-sided alpha between tails and across a Bonferroni family.
  tail <- (1 - conf_level)/2
  if (adjust == "bonferroni") tail <- tail/m
  half <- stats::qt(tail, df, lower.tail = FALSE)*se
  out <- data.frame(
    hypothesis = labels, test = "t", estimate = est, null = null, se = se,
    ci_lower = est - half, ci_upper = est + half, statistic = statistic,
    df_1 = 1, df_2 = df, p_value = p,
    p_adjusted = stats::p.adjust(p, method = adjust, n = m),
    status = ifelse(valid, "estimable", "not_estimable"), row.names = NULL
  )
  if (joint) {
    F_value <- p_joint <- rank <- NA_real_
    status <- "not_estimable"
    if (all(valid) && all(se > 0)) {
      # Standardization makes the rank test invariant to the units of a row.
      eig <- eigen(S/outer(se, se), symmetric = TRUE)
      positive <- eig$values > max(eig$values)*1e-10
      rank <- sum(positive)
      delta <- (est - null)/se
      rotated <- drop(crossprod(eig$vectors, delta))
      if (any(abs(rotated[!positive]) > 1e-8*max(1, abs(delta)))) {
        status <- "incompatible_or_zero_variance"
      } else if (!rank) {
        status <- "zero_variance"
      } else {
        F_value <- sum(rotated[positive]^2/eig$values[positive])/rank
        p_joint <- stats::pf(F_value, rank, df, lower.tail = FALSE)
        status <- "estimable"
      }
    }
    if (all(valid) && any(se == 0)) status <- "zero_variance"
    out <- rbind(out, data.frame(
      hypothesis = "joint", test = "F",
      estimate = NA_real_, null = NA_real_, se = NA_real_, ci_lower = NA_real_,
      ci_upper = NA_real_, statistic = F_value, df_1 = rank, df_2 = df,
      p_value = p_joint, p_adjusted = p_joint, status = status
    ))
  }
  S[!valid, ] <- S[, !valid] <- NA_real_
  attr(out, "contrast_covariance") <- S
  attr(out, "linear_functions") <- L
  attr(out, "p_adjustment") <- adjust
  attr(out, "ci_adjustment") <- if (adjust == "bonferroni") adjust else "none"
  .as_dmar_tbl(out, conf_level = conf_level)
}
