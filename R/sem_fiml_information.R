#' Expected Information for a Gaussian Model With an Observed Anchor
#'
#' Compute the per-person Fisher information when one variable is always
#' observed and the other continuous variables are observed together.
#' Their observation probability can depend on the anchor. Supply independent
#' model coordinates and the implied joint mean vector and covariance matrix.
#'
#' @param parameter_estimate Named numeric vector of independent coordinates
#'   at a regular interior point. A smooth equality constraint can be built
#'   into the moment function. A parameter on an inequality boundary does
#'   not have the regular likelihood expansion used here.
#' @param moments Function taking the named coordinates and returning
#'   a list with a named numeric vector \code{mean} and a symmetric positive
#'   definite matrix \code{covariance} with matching row and column names.
#'   Put the always-observed anchor first. The moments must be smooth in an
#'   open neighborhood of the supplied coordinates.
#' @param response A single MCAR observation probability in (0, 1], or a
#'   numeric vector of length two giving the intercept and slope in a
#'   logistic model for observing the other variables given the anchor in
#'   its original units. These mechanism parameters are treated as known
#'   and distinct from the model parameters.
#' @param data Optional numeric matrix or data frame in the same column
#'   order. Each independent case must contain the anchor, followed by
#'   either all the remaining variables or none of them.
#' @details Conditional on the anchor, the Gaussian regression has an affine
#'   mean and a constant covariance. The expected information is the anchor's
#'   information plus the conditional information weighted by the probability
#'   of observing the response block. The first three weighted moments of the
#'   anchor are integrated against its fitted marginal distribution. Smooth
#'   first derivatives of the model moments use central numerical differences.
#'   The optional observed information uses the negative numerical Hessian
#'   of the observed-data log likelihood in the supplied coordinates. This
#'   differentiates through a nonlinear constraint, including its curvature.
#'
#'   For \code{\link{sem_information_criteria}}, evaluate at the constrained ML
#'   solution. Supply the whole-sample log likelihood, \code{N}, the number
#'   of independent coordinates, and expected information per observation.
#'   IBIC omits the prior density and depends on the parameterization. A
#'   Laplace approximation to a marginal likelihood also needs a prior
#'   density in those coordinates, with its Jacobian after reparameterization.
#'   Under a fixed distinct response process its likelihood factor cancels in
#'   comparisons on identical records. Changing the selection process changes
#'   the expectation even if the same fraction of records is complete.
#' @return A list with \code{information_expected} per observation and the
#'   average probability of observing the response block. When data are
#'   supplied it also includes \code{N}, \code{log_likelihood}, and the
#'   whole-sample \code{information_observed}.
#' @references
#' Bollen, K. A., Harden, J. J., Ray, S., & Zavisca, J. (2014).
#' BIC and alternative Bayesian information criteria in the selection of
#' structural equation models. \emph{Structural Equation Modeling, 21},
#' 1--19. \doi{10.1080/10705511.2014.856691}
#' @examples
#' distribution <- function(theta) {
#'   S <- matrix(c(1, theta[1L], theta[1L], 1 + theta[1L]^2), 2, 2)
#'   dimnames(S) <- list(c("x", "y"), c("x", "y"))
#'   list(mean = c(x = 0, y = 0), covariance = S)
#' }
#' sem_fiml_information(c(slope = 0.4), distribution, response = 0.7)
#' @family multivariate and latent variable methods
#' @author Ken Kelley \email{kkelley@@nd.edu}
#' @export
sem_fiml_information <- function(parameter_estimate, moments, response = 1,
                                 data = NULL) {
  theta <- parameter_estimate
  labels <- names(theta)
  if (!is.numeric(theta) || !is.null(dim(theta)) || !length(theta) ||
        any(!is.finite(theta)) || length(labels) != length(theta) ||
        anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    .dmar_refuse_argument("Supply finite, distinctly named coordinates.",
                          arg = "parameter_estimate")
  }
  if (!is.function(moments)) {
    .dmar_refuse_argument("Supply a function of the model coordinates.",
                          arg = "moments")
  }
  if (!is.numeric(response) || !is.null(dim(response)) ||
        !length(response) %in% 1:2 || any(!is.finite(response)) ||
        (length(response) == 1L && (response <= 0 || response > 1))) {
    .dmar_refuse_argument("Supply a probability or two logistic coefficients.",
                          arg = "response")
  }
  conditional <- function(par, expected_names = NULL) {
    names(par) <- labels
    values <- moments(par)
    if (!is.list(values)) {
      .dmar_refuse_argument("The moment function must return a list.",
                            arg = "moments")
    }
    mu <- values$mean
    S <- values$covariance
    nm <- names(mu)
    if (!is.numeric(mu) || !is.null(dim(mu)) || length(mu) < 2L ||
          any(!is.finite(mu)) || length(nm) != length(mu) ||
          anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm) ||
          (!is.null(expected_names) && !identical(nm, expected_names)) ||
          !is.matrix(S) || !is.numeric(S) ||
          !identical(dimnames(S), list(nm, nm)) || any(!is.finite(S)) ||
          !isSymmetric(S) ||
          inherits(try(chol(S), silent = TRUE), "try-error")) {
      .dmar_refuse_argument("Check the named mean and covariance in 'moments'.",
                            arg = "moments")
    }
    slope <- S[-1, 1L]/S[1L, 1L]
    list(anchor = unname(mu[1L]), variance = S[1L, 1L], mean = mu[-1L],
         slope = slope, V = S[-1L, -1L, drop = FALSE] -
           tcrossprod(slope)*S[1L, 1L], names = nm)
  }
  base <- conditional(theta)
  moment_values <- function(par) {
    v <- conditional(par, base$names)
    c(v$anchor, v$variance, v$mean + v$slope*(base$anchor - v$anchor),
      v$slope, v$V)
  }
  step <- .Machine$double.eps^(1/3)*pmax(1, abs(theta))
  derivative <- vapply(seq_along(theta), function(j) {
    delta <- numeric(length(theta))
    delta[j] <- step[j]
    (moment_values(theta + delta) - moment_values(theta - delta))/(2*step[j])
  }, numeric(length(moment_values(theta))))
  p <- length(base$mean)
  d <- length(theta)
  location <- derivative[2L + seq_len(p), , drop = FALSE]
  slope <- derivative[2L + p + seq_len(p), , drop = FALSE]
  covariance <- derivative[2L + 2L*p + seq_len(p^2), , drop = FALSE]
  inv <- chol2inv(chol(base$V))
  variance <- base$variance
  weight <- if (length(response) == 1L) {
    response*c(1, 0, variance)
  } else {
    vapply(0:2, function(k) {
      stats::integrate(function(z) {
        x <- base$anchor + sqrt(variance)*z
        stats::dnorm(z)*stats::plogis(response[1L] + response[2L]*x)*
          (sqrt(variance)*z)^k
      }, -Inf, Inf, rel.tol = 1e-10)$value
    }, numeric(1L))
  }
  expected <- tcrossprod(derivative[1L, ])/variance +
    tcrossprod(derivative[2L, ])/(2*variance^2) +
    weight[1L]*crossprod(location, inv %*% location) +
    weight[3L]*crossprod(slope, inv %*% slope)
  cross <- crossprod(location, inv %*% slope)
  expected <- expected + weight[2L]*(cross + t(cross))
  transformed <- lapply(seq_len(d), function(j) {
    inv %*% matrix(covariance[, j], p, p)
  })
  for (i in seq_len(d)) {
    for (j in seq_len(d)) {
      expected[i, j] <- expected[i, j] +
        weight[1L]*sum(transformed[[i]]*t(transformed[[j]]))/2
    }
  }
  dimnames(expected) <- list(labels, labels)
  # Rank on a standardized scale so coordinates in different units coexist.
  if (any(diag(expected) <= 0) ||
        qr(stats::cov2cor(expected), tol = 1e-9)$rank < d) {
    .dmar_refuse_argument(
      "The design does not identify independent coordinates.",
      arg = "parameter_estimate"
    )
  }
  out <- list(information_expected = expected, mean_response = weight[1L])
  if (is.null(data)) return(out)
  x <- as.matrix(data)
  if (!is.numeric(x) || nrow(x) < 1L || !identical(colnames(x), base$names) ||
        any(!is.finite(x[, 1L])) || any(is.infinite(x)) ||
        any(!rowSums(!is.na(x[, -1L, drop = FALSE])) %in% c(0L, p))) {
    .dmar_refuse_argument(
      "Check the anchor, column names and response pattern.", arg = "data"
    )
  }
  complete <- stats::complete.cases(x)
  if (length(response) == 1L && response == 1 && any(!complete)) {
    .dmar_refuse_argument("Incomplete records conflict with response = 1.",
                          arg = "response")
  }
  negative_loglik <- function(par) {
    v <- conditional(par, base$names)
    value <- -sum(stats::dnorm(x[, 1L], v$anchor, sqrt(v$variance), log = TRUE))
    n <- sum(complete)
    if (n == 0L) return(value)
    fitted <- outer(x[complete, 1L] - v$anchor, v$slope) +
      matrix(v$mean, n, p, byrow = TRUE)
    residual <- t(x[complete, -1L, drop = FALSE] - fitted)
    ch <- chol(v$V)
    whitened <- forwardsolve(t(ch), residual)
    value + (n*(p*log(2*pi) + 2*sum(log(diag(ch)))) + sum(whitened^2))/2
  }
  out$N <- nrow(x)
  out$log_likelihood <- -negative_loglik(theta)
  out$information_observed <- stats::optimHess(theta, negative_loglik)
  out
}
