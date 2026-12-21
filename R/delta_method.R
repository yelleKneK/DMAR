#' First Order Inference for a Function of Model Coefficients
#'
#' Estimate a scalar differentiable function of named coefficients, its
#' delta-method standard error and a normal-theory confidence interval.
#' @param model A fitted object whose \code{coef()} method returns a finite
#'   named vector and whose \code{vcov()} method supplies the corresponding
#'   sampling covariance. Alternatively supply a named coefficient vector.
#' @param g A function of that named vector returning one finite real value.
#' @param cov_matrix Optional sampling covariance matrix of the estimated
#'   coefficients. Required for vector input. Both dimensions must have the
#'   coefficient names. They are reordered to match the fitted coefficients.
#'   A design-appropriate robust covariance can be supplied here.
#' @param gradient Optional function returning the named first derivatives
#'   at its argument, or a named gradient evaluated at the coefficients.
#'   Without it, the function uses central differences with a numerical
#'   smoothness check. Supply an analytical derivative when numerical
#'   perturbations approach the boundary of the domain.
#' @param conf_level Nominal confidence level. Default 0.95.
#' @details If the coefficient covariance is V and the derivative vector is d,
#'   the estimated variance is d' V d. The approximate interval applies a
#'   normal critical value on the scale returned by g. The target must be
#'   differentiable near the population parameter and have positive
#'   first-order sampling variance. A zero estimated variance produces a
#'   warning and unavailable limits. At a stationary point a higher-order
#'   analysis may be needed. A ratio with a denominator near zero can have
#'   poor coverage even when the computed gradient is finite. Limits are
#'   unbounded and can extend outside the parameter space.
#' @return A one-row fitted table with the estimate, standard error and
#'   interval limits. Its \code{gradient} attribute records the derivatives
#'   in coefficient order.
#' @references Oehlert, G. W. (1992). A note on the delta method.
#'   \emph{The American Statistician, 46}, 27--29.
#'   \doi{10.1080/00031305.1992.10475842}
#' @examples
#' fit <- lm(mpg ~ wt + hp, data = mtcars)
#' delta_method(fit, function(b) b[["wt"]]/b[["hp"]])
#' @export
delta_method <- function(model, g, cov_matrix = NULL, gradient = NULL,
                         conf_level = 0.95) {
  .dmar_check_conf_level(conf_level)
  if (!is.function(g)) .dmar_refuse_argument("Supply g as a scalar function.",
    arg = "g"
  )
  raw <- is.numeric(model) && is.null(dim(model))
  theta <- if (raw) model else stats::coef(model)
  labels <- names(theta)
  if (!is.numeric(theta) || !is.null(dim(theta)) || !length(theta) ||
        any(!is.finite(theta)) || is.null(labels) || anyNA(labels) ||
        any(!nzchar(labels)) || anyDuplicated(labels)) {
    .dmar_refuse_argument(
      "The model must supply a finite vector of uniquely named coefficients.",
      arg = "model"
    )
  }
  if (is.null(cov_matrix)) {
    if (raw) .dmar_refuse_argument(
      "Supply cov_matrix with a coefficient vector.",
      arg = "cov_matrix"
    )
    cov_matrix <- stats::vcov(model)
  }
  match_labels <- function(x) {
    length(x) == length(labels) && !anyDuplicated(x) && setequal(x, labels)
  }
  if (!is.matrix(cov_matrix) || !is.numeric(cov_matrix) ||
    !match_labels(rownames(cov_matrix)) || !match_labels(colnames(
    cov_matrix
  ))) {
    .dmar_refuse_argument(
      "Name the rows and columns of cov_matrix with the model coefficients.",
      arg = "cov_matrix"
    )
  }
  V <- cov_matrix[labels, labels, drop = FALSE]
  if (any(!is.finite(V)) || any(diag(V) < 0)) {
    .dmar_refuse_argument(
      "Supply finite covariances and nonnegative variances.",
      arg = "cov_matrix"
    )
  }
  scales <- sqrt(diag(V))
  if (any(V[scales == 0, , drop = FALSE] != 0) ||
        any(V[, scales == 0, drop = FALSE] != 0)) {
    .dmar_refuse_argument("A zero variance must have zero covariances.",
      arg = "cov_matrix"
    )
  }
  positive <- which(scales > 0)
  if (length(positive)) {
    correlation <- stats::cov2cor(V[positive, positive, drop = FALSE])
    if (any(!is.finite(correlation)) ||
          !isSymmetric(unname(correlation), tol = 64*.Machine$double.eps)) {
      .dmar_refuse_argument("Supply a symmetric sampling covariance matrix.",
        arg = "cov_matrix"
      )
    }
    spectrum <- eigen(correlation, symmetric = TRUE)
    threshold <- 64*.Machine$double.eps*length(positive)*max(spectrum$values)
    if (min(spectrum$values) < -threshold) {
      .dmar_refuse_argument(
        "The coefficient covariance must be positive semidefinite.",
        arg = "cov_matrix"
      )
    }
  }
  evaluate <- function(b) {
    v <- g(b)
    if (!is.numeric(v) || !is.null(dim(v)) || length(v) != 1L || !is.finite(
      v
    )) {
      .dmar_refuse_argument(
        "g must return one finite number at the evaluated coefficients.",
        arg = "g"
      )
    }
    unname(v)
  }
  estimate <- evaluate(theta)
  if (is.null(gradient)) {
    d <- .delta_gradient(theta, scales, evaluate, estimate)
  } else {
    d <- if (is.function(gradient)) gradient(theta) else gradient
    if (!is.numeric(d) || !is.null(dim(d)) || any(!is.finite(d)) ||
          !match_labels(names(d))) {
      .dmar_refuse_argument(
        "Supply a finite derivative for each named coefficient.",
        arg = "gradient"
      )
    }
    d <- d[labels]
  }

  se <- 0
  if (length(positive)) {
    z <- d[positive]*scales[positive]
    size <- max(abs(z))
    if (!is.finite(size)) .dmar_refuse_argument(
      "The scaled gradient exceeds numerical range.",
      arg = "gradient"
    )
    if (size > 0) {
      projected <- drop(crossprod(spectrum$vectors, z/size))
      se <- size*sqrt(sum(pmax(0, spectrum$values)*projected^2))
    }
  }
  if (!is.finite(se)) .dmar_refuse_argument(
    "The standard error exceeds numerical range.",
    arg = "g"
  )
  margin <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)*se
  if (se == 0) {
    .dmar_warn(
      "First-order variation is zero. The normal interval is unavailable.",
      "zero_delta_variance"
    )
    margin <- NA_real_
  }
  out <- data.frame(
    estimate = estimate, se = se, ci_lower = estimate - margin,
    ci_upper = estimate + margin
  )
  attr(out, "gradient") <- d
  .as_dmar_tbl(out, conf_level = conf_level)
}

.delta_gradient <- function(theta, scales, evaluate, estimate) {
  d <- theta
  for (i in seq_along(theta)) {
    scale <- max(abs(theta[i]), scales[i])
    if (scale == 0) scale <- 1
    step <- .Machine$double.eps^(1/3)*scale
    slopes <- function(h) {
      lo <- hi <- theta
      lo[i] <- theta[i] - h
      hi[i] <- theta[i] + h
      if (lo[i] == theta[i] || hi[i] == theta[i]) {
        .dmar_refuse_argument(
          "Numerical perturbation is unresolved. Supply a gradient.",
          arg = "gradient"
        )
      }
      c(
        (estimate - evaluate(lo))/(theta[i] - lo[i]),
        (evaluate(hi) - estimate)/(hi[i] - theta[i])
      )
    }
    outer <- slopes(step)
    inner <- slopes(step/2)
    if (any(!is.finite(c(outer, inner)))) {
      .dmar_refuse_argument(
        "Numerical derivatives are nonfinite. Supply a gradient.",
        arg = "gradient"
      )
    }
    gap <- abs(diff(inner))
    if (gap > 0.01*max(abs(inner)) && gap >= 0.8*abs(diff(outer))) {
      .dmar_refuse_argument(
        base::c(
          "One-sided derivatives disagree. Check differentiability or ",
          "provide a gradient."
        ),
        arg = "g"
      )
    }
    d[i] <- mean(inner) + (mean(inner) - mean(outer))/3
  }
  d
}
