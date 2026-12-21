#' Paired Confidence Intervals for RMSEA and CFI Differences
#'
#' Estimates the population difference between the fit indices of two models
#' fitted to the same independent cases or sample covariance. Either model
#' may be misspecified. A positive RMSEA difference and a negative CFI
#' difference indicate worse fit of the first model on the corresponding index.
#'
#' @param fit_a,fit_b Admissible single-group normal-likelihood ML covariance
#'   structure fits on the same continuous variables. The models may be
#'   nonnested. Free parameters must be locally identified and unconstrained.
#' @param baseline Optional fit of the common CFI baseline on the same data.
#'   The default independence model estimates all manifest variances freely.
#' @param moment_covariance \code{"empirical"} uses the observed fourth
#'   moments of the complete raw cases. \code{"normal"} assumes multivariate
#'   normality and can also use a fit to a supplied covariance matrix.
#' @param method \code{"bias_corrected"} gives the Wald interval with the
#'   second-order correction to each discrepancy in Lai (2020) and its
#'   accompanying R code. \code{"wald"} uses the uncorrected ML discrepancies.
#' @param conf_level Nominal confidence level for each two-sided interval.
#' @details With discrepancies \eqn{F_A,F_B,F_Z}, the contrasts are
#'   \eqn{\sqrt{F_A/df_A}-\sqrt{F_B/df_B}} and \eqn{(F_B-F_A)/F_Z}.
#'   The discrepancy bias correction subtracts \eqn{tr(Q\Gamma)/(2N)},
#'   where \eqn{Q} is the Hessian of the minimized discrepancy with respect
#'   to the unique covariance moments. The candidate discrepancies are
#'   bounded below by zero. The gradients of the two model discrepancies
#'   and the common baseline act on the same moment covariance.
#'
#'   If either candidate is at the RMSEA boundary, the point contrast is
#'   retained and its ordinary differentiable Wald interval is unavailable.
#'   A nonpositive baseline discrepancy leaves CFI undefined. Finite
#'   gradients and a positive sampling variance are required for each
#'   reported interval. Raw data and a common sample are required for an
#'   empirical fourth-moment calculation. The analysis concerns covariance
#'   models with positive df, complete continuous observations and random
#'   variables. Models with a mean structure, weights, clusters, equality
#'   or inequality restrictions, or categorical estimators require extensions.
#' @return A fitted table with the point estimate, paired standard error,
#'   confidence interval, and status for each A-minus-B contrast. The
#'   \code{discrepancies} attribute records the raw and adjusted ML
#'   discrepancy for each candidate and the baseline.
#' @references Lai, K. (2020). Confidence interval for RMSEA or CFI
#'   difference between nonnested models. \emph{Structural Equation
#'   Modeling, 27}, 16--32. \doi{10.1080/10705511.2019.1631704}
#' @examples
#' d <- lavaan::HolzingerSwineford1939
#' a <- lavaan::cfa("v =~ x1+x2+x3+x4+x5+x6", data = d)
#' b <- lavaan::cfa("v =~ x1+x2+x3; t =~ x4+x5+x6", data = d)
#' sem_fit_difference_ci(a, b)
#' @export
sem_fit_difference_ci <- function(fit_a, fit_b, baseline = NULL,
                                  moment_covariance = c("empirical", "normal"),
                                  method = c("bias_corrected", "wald"),
                                  conf_level = 0.95) {
  moment_covariance <- match.arg(moment_covariance)
  method <- match.arg(method)
  .sem_probability(conf_level, "conf_level")
  fits <- list(A = fit_a, B = fit_b)
  if (!is.null(baseline)) fits$baseline <- baseline
  signatures <- lapply(fits, function(fit) {
    opt <- .sem_fit_check(fit)
    pt <- lavaan::parTable(fit)
    free <- pt$free > 0L
    at_bound <- any(pt$op == "~~" & pt$lhs == pt$rhs & free & pt$est <= 0)
    for (side in intersect(c("lower", "upper"), names(pt))) {
      active <- free & is.finite(pt[[side]])
      close <- abs(pt$est - pt[[side]]) <=
        .Machine$double.eps^(2/3)*pmax(1, abs(pt$est))
      at_bound <- at_bound || any(active & close, na.rm = TRUE)
    }
    if (!identical(opt$estimator, "ML") || opt$likelihood != "normal" ||
          isTRUE(opt$meanstructure) || !identical(opt$missing, "listwise") ||
          isTRUE(opt$.sampling.weights) || length(fit@Data@cluster) ||
          lavaan::lavInspect(fit, "ngroups") != 1L ||
          lavaan::lavInspect(fit, "nlevels") != 1L ||
          length(lavaan::lavNames(fit, "ov.ord")) ||
          (isTRUE(opt$fixed.x) && length(lavaan::lavNames(fit, "ov.x"))) ||
          any(pt$op %in% c("==", "<", ">")) ||
          anyDuplicated(pt$free[free]) || at_bound) {
      .dmar_refuse_argument(
        c("Fit differences require single-group, unconstrained, complete ",
          "continuous-variable ML covariance models with random variables."),
        arg = "fit"
      )
    }
    .sem_comparison_signature(fit, .sem_likelihood_check(fit, opt, "fit",
                                                         "AIC"))
  })
  .sem_comparison_check(signatures)
  S <- lavaan::lavInspect(fit_a, "sampstat")$cov
  N <- lavaan::lavInspect(fit_a, "nobs")
  if (min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    .dmar_refuse_argument("The common covariance must be positive definite.",
                          arg = "fit_a")
  }
  index <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)
  i <- index[, 1L]
  j <- index[, 2L]
  # Each diagonal occurs once and each off-diagonal twice in vec(S).
  weight <- ifelse(i == j, 1, 2)
  gaussian <- function(M) M[i, i]*M[j, j] + M[i, j]*M[j, i]
  if (moment_covariance == "normal") {
    Gamma <- gaussian(S)
  } else {
    if (is.null(lavaan::lavInspect(fit_a, "case.idx"))) {
      .dmar_refuse_argument(
        "Empirical moment covariance requires complete raw observations.",
        arg = "moment_covariance"
      )
    }
    raw <- lavaan::lavInspect(fit_a, "data")[, rownames(S), drop = FALSE]
    X <- scale(raw, center = TRUE, scale = FALSE)
    G <- sweep(X[, i, drop = FALSE]*X[, j, drop = FALSE], 2L, S[index], "-")
    Gamma <- crossprod(G)/N
  }
  K <- chol2inv(chol(S))
  WW <- tcrossprod(weight)/2
  trace_common <- sum(WW*gaussian(K)*Gamma)
  profile <- function(fit) {
    implied <- lavaan::lavInspect(fit, "cov.ov")
    vars <- rownames(implied)
    loc <- match(rownames(S), vars)
    label <- matrix(NA_integer_, nrow(S), ncol(S))
    label[index] <- seq_len(nrow(index))
    label[cbind(j, i)] <- seq_len(nrow(index))
    positions <- label[loc, loc, drop = FALSE][index]
    Phi <- implied[loc, loc, drop = FALSE]
    inv <- chol2inv(chol(Phi))
    gradient <- weight*(inv[index] - K[index])
    # Envelope theorem: Q = F_ss - F_sθ F_θθ^-1 F_θs at the optimum.
    delta <- lavaan::lavInspect(fit, "delta")[positions, , drop = FALSE]
    H <- 2*lavaan::lavInspect(fit, "hessian")
    U <- tryCatch(chol(H), error = function(e) NULL)
    if (is.null(U) || qr(delta)$rank != ncol(delta)) {
      .dmar_refuse("The observed model Hessian or Jacobian is singular.",
                   "computation_failed")
    }
    cross <- crossprod(delta, WW*gaussian(inv))
    projection <- forwardsolve(t(U), cross)
    correction <- trace_common - sum((projection %*% Gamma)*projection)
    # The discrepancy is a sum over the whitened covariance eigenvalues.
    # log1p protects a nearly exact fit against log-determinant cancellation.
    L <- t(chol(Phi))
    whitened <- forwardsolve(L, S)
    whitened <- t(forwardsolve(L, t(whitened)))
    d <- eigen(whitened, symmetric = TRUE, only.values = TRUE)$values - 1
    discrepancy <- sum(d - log1p(d))
    list(discrepancy = max(0, discrepancy), bias = correction/(2*N),
         gradient = gradient,
         df = unname(lavaan::fitMeasures(fit, "df")))
  }
  moments <- lapply(fits, profile)
  if (any(vapply(moments[1:2], "[[", numeric(1L), "df") <= 0)) {
    .dmar_refuse_argument("Both candidates need positive degrees of freedom.",
                          arg = "fit")
  }
  if (is.null(baseline)) {
    # Profile of the independence model, with its variances estimated.
    off <- i != j
    inv <- diag(1/diag(S))
    F0 <- sum(log(diag(S))) - 2*sum(log(diag(chol(S))))
    moments$baseline <- list(
      discrepancy = max(0, F0), df = sum(off),
      gradient = weight*(inv[index] - K[index]),
      bias = (trace_common - sum(diag(Gamma)[!off]/diag(S)^2))/(2*N)
    )
  }
  moment_column <- function(field) vapply(moments, "[[", numeric(1L), field)
  raw <- moment_column("discrepancy")
  bias <- moment_column("bias")
  discrepancy <- if (method == "bias_corrected") raw - bias else raw
  discrepancy[1:2] <- pmax(discrepancy[1:2], 0)
  df <- moment_column("df")
  gradients <- vapply(moments, "[[", numeric(nrow(index)), "gradient")
  rmsea <- sqrt(discrepancy[1:2]/df[1:2])
  est <- c(rmsea[1L] - rmsea[2L], NA_real_)
  se <- rep(NA_real_, 2L)
  status <- c("rmsea_boundary", "baseline_nonpositive")
  calc_se <- function(weights) {
    g <- drop(gradients %*% weights)
    sqrt(max(0, drop(crossprod(g, Gamma %*% g))/N))
  }
  if (all(discrepancy[1:2] > nrow(S)*.Machine$double.eps)) {
    weights <- c(1, -1)/(2*sqrt(df[1:2]*discrepancy[1:2]))
    se[1L] <- calc_se(c(weights, 0))
    status[1L] <- "ok"
  }
  if (discrepancy[3L] > nrow(S)*.Machine$double.eps) {
    est[2L] <- (discrepancy[2L] - discrepancy[1L])/discrepancy[3L]
    se[2L] <- calc_se(c(-1, 1, -est[2L])/discrepancy[3L])
    status[2L] <- "ok"
  }
  zero <- is.finite(se) & se <= .Machine$double.eps
  status[zero] <- "zero_sampling_variance"
  se[zero] <- NA_real_
  z <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)
  out <- data.frame(
    term = c("rmsea_difference", "cfi_difference"), estimate = unname(est),
    se = se, ci_lower = unname(est) - z*se, ci_upper = unname(est) + z*se,
    status = status, method = method, moment_covariance = moment_covariance
  )
  attr(out, "discrepancies") <- data.frame(
    model = names(moments), df = unname(df), raw = unname(raw),
    estimated_bias = unname(bias), used = unname(discrepancy)
  )
  .as_dmar_tbl(out, conf_level = conf_level)
}
