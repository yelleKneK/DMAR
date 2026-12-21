#' RMSEA Confidence Intervals for Continuous Mean and Covariance Models
#'
#' Estimate population RMSEA and its interval for a fitted growth model
#' using Lai's (2020) bias correction and a Wald interval on the
#' discrepancy scale. The covariance of sample means and covariances is
#' estimated empirically. The nonzero eigenvalues may differ.
#'
#' @param fit A converged single-group continuous lavaan ML fit with a mean
#'   structure, the normal likelihood (N scaling), independent complete
#'   observations, and joint modeling of all observed variables. A robust
#'   ML test or standard error may have been requested. Linear equality
#'   constraints are supported. The optimum must be regular and interior.
#' @param conf_level Nominal two-sided confidence level, default .90.
#' @param method The W3 interval uses the average of the first- and
#'   second-order variance estimates (Equation 47). W2 uses the full
#'   second-order correction (Equation 39). W1 uses the first-order
#'   variance only (Equation 38). Lai recommends W2 or W3.
#' @details The point estimate uses the bias-corrected ML discrepancy
#'   (Equations 36 and 40). The Wald limits use the signed bias-corrected
#'   discrepancy before truncating each endpoint at zero and taking the
#'   square root after division by the model df. The variance combines
#'   the first derivative of the minimized discrepancy with the
#'   covariance of the empirical moments. W2 and W3 also use its
#'   curvature after accounting for estimation of the model parameters
#'   (Equations 41--44). The calculation requires raw continuous data
#'   with finite fourth moments. Each row must be one independent unit,
#'   with repeated measures in separate columns. The interval is
#'   asymptotic. Small samples, weak identification and heavy tails can
#'   affect its coverage. An inadmissible solution (e.g., a negative latent
#'   variance) cannot produce an interval here. Lai's simulation software
#'   retained all converged solutions, so coverage among admissible fits
#'   can differ from the published rates. Applications include other regular,
#'   identified
#'   mean-and-covariance structure models under these assumptions.
#' @return A fitted table with the lower limit, bias-corrected RMSEA,
#'   and upper limit. The \code{discrepancy} attribute gives the observed
#'   and signed corrected discrepancy, the estimated bias, its analysis
#'   standard error, both underlying variances, model df and sample size.
#' @references Lai, K. (2020). Better confidence intervals for RMSEA in
#'   growth models given nonnormal data. \emph{Structural Equation
#'   Modeling: A Multidisciplinary Journal, 27}(2), 255--274.
#'   \doi{10.1080/10705511.2019.1643246}
#' @seealso \code{\link{ci_rmsea}}, \code{\link{sem_fit_measures}}
#' @examples
#' model <- "i =~ 1*t1 + 1*t2 + 1*t3 + 1*t4
#'           s =~ 0*t1 + 1*t2 + 2*t3 + 3*t4"
#' fit <- lavaan::growth(model, data = lavaan::Demo.growth)
#' sem_fit_growth_ci(fit)
#' @export
sem_fit_growth_ci <- function(fit, conf_level = 0.90, method = c(
  "W3", "W2",
  "W1"
)) {
  .dmar_check_conf_level(conf_level)
  method <- match.arg(method)
  if (!inherits(fit, "lavaan")) {
    .dmar_refuse_argument("Supply a fitted lavaan mean-and-covariance model.",
      arg = "fit"
    )
  }
  opt <- lavaan::lavInspect(fit, "options")
  if (!isTRUE(lavaan::lavInspect(fit, "converged")) ||
        lavaan::lavInspect(fit, "ngroups") != 1L ||
        lavaan::lavInspect(fit, "nlevels") != 1L ||
        length(lavaan::lavNames(fit, "ov.ord")) ||
        !isTRUE(opt$meanstructure) || opt$estimator != "ML" ||
        opt$likelihood != "normal" || isTRUE(opt$conditional.x) ||
        isTRUE(opt$correlation) || length(fit@Data@cluster) ||
        fit@Data@data.type != "full" ||
        (isTRUE(opt$fixed.x) && length(lavaan::lavNames(fit, "ov.x"))) ||
        length(unlist(fit@Data@sampling.weights))) {
    .dmar_refuse_argument(
      c(
        "Supply a converged single-group, single-level, continuous ",
        base::paste0(
          "normal-likelihood ML fit to independent raw observations with a ",
          "joint mean structure and no sampling weights."
        )
      ),
      arg = "fit"
    )
  }
  data <- lavaan::lavInspect(fit, "data")
  n <- lavaan::lavInspect(fit, "nobs")
  if (!is.matrix(data) || nrow(data) != n || any(!is.finite(data)) ||
        n <= ncol(data)) {
    .dmar_refuse_argument(
      base::c(
        "Independent complete raw observations with nonsingular covariance ",
        "are required."
      ),
      arg = "fit"
    )
  }
  if (!isTRUE(.sem_admissible(fit, explain = FALSE))) {
    .dmar_refuse_argument(
      "The fitted mean-and-covariance model must be admissible.",
      arg = "fit"
    )
  }
  parameters <- lavaan::parTable(fit)
  at_bound <- function(bound) {
    if (is.null(bound)) {
      return(FALSE)
    }
    tolerance <- sqrt(.Machine$double.eps)*(1 + abs(bound))
    any(parameters$free > 0L & is.finite(bound) &
          abs(parameters$est - bound) <= tolerance, na.rm = TRUE)
  }
  if (at_bound(parameters$lower) || at_bound(parameters$upper)) {
    .dmar_refuse_argument(
      "The interval requires an optimum interior to each parameter bound.",
      arg = "fit"
    )
  }
  information <- lavaan::lavInspect(fit, "hessian")*2
  derivatives <- unclass(lavaan::lavInspect(fit, "delta"))
  constraints <- fit@Model@con.jac
  if (length(fit@Model@ceq.nonlinear.idx) || length(attr(
    constraints,
    "cin.idx"
  ))) {
    .dmar_refuse_argument(
      base::c(
        "This calculation supports fixed parameters and linear equality ",
        "constraints."
      ),
      arg = "fit"
    )
  }
  if (nrow(constraints)) {
    qr_constraint <- qr(t(constraints))
    direction <- qr.Q(qr_constraint, complete = TRUE)
    direction <- direction[, seq_len(ncol(direction)) > qr_constraint$rank,
      drop = FALSE
    ]
    derivatives <- derivatives %*% direction
    information <- crossprod(direction, information %*% direction)
  }

  # The saturated joint mean-and-covariance model has one parameter per
  # observed moment. The equality projection retained each free direction.
  df <- nrow(derivatives) - ncol(derivatives)
  if (df <= 0) {
    .dmar_refuse_argument("RMSEA requires positive model degrees of freedom.",
      arg = "fit"
    )
  }
  p <- ncol(data)
  index <- which(lower.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  x <- sweep(data, 2L, colMeans(data))
  S <- crossprod(x)/n
  implied <- lavaan::lavInspect(fit, "implied")
  sigma <- as.matrix(implied$cov)
  residual_mean <- colMeans(data) - as.numeric(implied$mean)
  covariance_rows <- nrow(index)
  if (nrow(derivatives) != p + covariance_rows ||
        !identical(colnames(data), colnames(sigma))) {
    .dmar_refuse_argument(
      "The fitted moments do not match the observed variable order.",
      arg = "fit"
    )
  }
  positive_chol <- function(x, what) {
    tryCatch(chol(x), error = function(e) {
      .dmar_refuse(
        paste0("A positive-definite ", what, " is required."),
        "computation_failed"
      )
    })
  }
  sample_root <- positive_chol(S, "sample covariance")
  fitted_root <- positive_chol(sigma, "fitted covariance")
  sample_inverse <- chol2inv(sample_root)
  A <- chol2inv(fitted_root)
  u <- drop(A %*% residual_mean)
  D <- lavaan::lav_matrix_duplication(p)
  gradient <- c(2*u, crossprod(D, as.vector(A - sample_inverse)))
  means <- seq_len(p)
  covariances <- p + seq_len(covariance_rows)
  curvature <- matrix(0, length(gradient), length(gradient))
  curvature[means, means] <- 2*A
  curvature[covariances, covariances] <- crossprod(D, kronecker(
    sample_inverse,
    sample_inverse
  ) %*% D)

  # Profile the curvature over the free parameter directions. The cross
  # derivative for the means includes the mean residual under misspecification.
  if (ncol(derivatives)) {
    dm <- derivatives[means, , drop = FALSE]
    ds <- derivatives[covariances, , drop = FALSE]
    residual_derivative <- vapply(means, function(j) {
      as.vector(tcrossprod(A[, j], u) + tcrossprod(u, A[, j]))
    }, numeric(p^2))
    K_mean <- -2*crossprod(dm, A) - crossprod(ds, crossprod(
      D,
      residual_derivative
    ))
    K_cov <- -crossprod(ds, crossprod(D, kronecker(A, A) %*% D))
    profiled <- forwardsolve(
      t(positive_chol(
        information,
        "observed parameter Hessian"
      )),
      cbind(K_mean, K_cov)
    )
    curvature <- curvature - crossprod(profiled)
  }
  # Influence functions for means and ML covariances, in lavaan vech order.
  products <- x[, index[, 1], drop = FALSE]*x[, index[, 2], drop = FALSE]
  scores <- cbind(x, sweep(products, 2L, colMeans(products)))
  gamma <- crossprod(scores)/n
  Q_gamma <- curvature %*% gamma
  bias <- sum(diag(Q_gamma))/(2*n)
  variance_1 <- sum((scores %*% gradient)^2)/n^2
  variance_2 <- variance_1 + max(0, sum(Q_gamma*t(Q_gamma)))/(2*n^2)
  se <- sqrt(switch(method,
    W1 = variance_1,
    W2 = variance_2,
    W3 = (variance_1 + variance_2)/2
  ))
  discrepancy <- sum(residual_mean*u) + 2*sum(
    log(diag(fitted_root)) - log(diag(sample_root))
  ) + sum(S*A) - p
  if (!all(is.finite(c(discrepancy, bias, se)))) {
    .dmar_refuse(
      "The empirical moments exceed the numeric range for this interval.",
      "computation_failed"
    )
  }
  corrected <- discrepancy - bias
  z <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)
  values <- sqrt(pmax(0, corrected + c(-z, 0, z)*se)/df)
  out <- data.frame(term = c("ci_lower", "rmsea", "ci_upper"), value = values)
  attr(out, "ci_method") <- method
  attr(out, "discrepancy") <- c(
    observed = discrepancy, corrected = corrected,
    bias = bias, se = se, variance_1 = variance_1, variance_2 = variance_2,
    df = df, N = n
  )
  .as_dmar_tbl(out, conf_level = conf_level, subclass = "dmar_ci_long")
}
