# --- Internal: turn input (matrix or long-format) into an n x k wide matrix.
.within_to_matrix <- function(x, id = NULL, time = NULL, outcome = NULL) {
  if (is.matrix(x) || is.data.frame(x)) {
    if (is.null(id) && is.null(time) && is.null(outcome)) {
      # Wide format already
      m <- as.matrix(x)
      if (!is.numeric(m)) {
        .dmar_refuse_argument(
          "'x' must be a numeric matrix or data.frame.",
          arg = "x"
        )
      }
      if (anyNA(m)) {
        .dmar_refuse_argument(
          "Missing values are not supported; remove or impute first.",
          arg = NULL
        )
      }
      return(m)
    }
    # Long format
    if (is.null(id) || is.null(time) || is.null(outcome)) {
      .dmar_refuse_argument(
        base::c(
          "For long-format input, supply 'id', 'time', and 'outcome' ",
          "column names."
        ),
        arg = c("id", "time", "outcome")
      )
    }
    for (col in c(id, time, outcome)) {
      if (!col %in% names(x)) {
        .dmar_refuse_argument(c(
          "Column '", col, "' not in 'x'."
        ), arg = "x")
      }
    }
    if (anyNA(x[[outcome]]) || anyNA(x[[id]]) || anyNA(x[[time]])) {
      .dmar_refuse_argument(
        "Missing values are not supported; remove or impute first.",
        arg = NULL
      )
    }
    m <- stats::reshape(
      data = as.data.frame(x[, c(id, time, outcome)]),
      timevar = time,
      idvar = id,
      direction = "wide"
    )
    out <- as.matrix(m[, -1, drop = FALSE])
    rownames(out) <- m[[1]]
    storage.mode(out) <- "double"
    return(out)
  }
  .dmar_refuse_argument(
    "'x' must be a numeric matrix or a data.frame.",
    arg = "x"
  )
}


# --- Internal: residual covariance matrix in orthonormal-contrast space.
# Given an n x k wide matrix, build a (k-1) x k Helmert-like contrast that
# orthonormalizes the (k-1)-dim space orthogonal to the constant vector,
# then return the (k-1) x (k-1) covariance matrix of the contrast scores.
.within_contrast_cov <- function(Y) {
  k <- ncol(Y)
  # Helmert contrasts (k-1 columns), then orthonormalize.
  H <- stats::contr.helmert(k) # k x (k-1)
  M <- t(qr.Q(qr(H))) # (k-1) x k orthonormal rows
  S <- stats::cov(Y %*% t(M)) # (k-1) x (k-1) covariance
  list(S = S, n = nrow(Y), k = k, M = M)
}

# --- Internal: whether the scores have no error variation.
# TRUE when every residual of the additive subjects-by-conditions model is
# within 64 machine epsilons of the largest absolute score, the size of the
# rounding error in forming them (the rule of icc()'s decomposition). The
# covariance matrix of the orthonormal contrasts is then 0, so the
# sphericity statistics and the epsilons, ratios of its eigenvalues, are
# not defined, and the residual mean square of the within-subjects F is 0.
.within_zero_error <- function(Y) {
  resid <- Y - outer(rowMeans(Y), colMeans(Y), "+") + mean(Y)
  max(abs(resid)) <= 64*.Machine[["double.eps"]]*max(abs(Y))
}

# --- Internal: the warning for scores with no error variation, given by
# the function the user called (`fun`), which names what it reports as NA.
.within_zero_error_warning <- function(fun, what) {
  .dmar_warn(c(
    fun, "(): every score is the sum of a subject effect and a condition ",
    "effect, so the covariance matrix of the contrasts among the ",
    "conditions is 0 and the error variance is 0. ", what, " The F-based ",
    "tests assume an error variance above 0, which these scores cannot ",
    "estimate."
  ), "error_variance_zero")
}


#' Mauchly's Test of Sphericity for a One-Way Within-Subjects Design
#'
#' Tests the null hypothesis that the covariance matrix of the orthonormal
#' contrasts among the \eqn{k} repeated measurements is proportional to the
#' identity (the \emph{sphericity} assumption underlying univariate
#' repeated measures \emph{F}-tests).
#'
#' @param x Either an \eqn{n \times k} numeric matrix or
#'   \code{data.frame} (rows = subjects, columns = repeated measurements);
#'   \emph{or} a long-format \code{data.frame} together with \code{id},
#'   \code{time}, and \code{outcome} column names.
#' @param id Column name in \code{x} identifying the subject when \code{x} is in
#'   long format (\code{NULL} otherwise).
#' @param time Column name in \code{x} identifying the within-subjects factor
#'   level when \code{x} is in long format (\code{NULL} otherwise).
#' @param outcome Column name in \code{x} identifying the dependent variable
#'   when \code{x} is in long format (\code{NULL} otherwise).
#'
#' @return A one-row \code{data.frame} with columns \code{W} (Mauchly's
#'   statistic), \code{statistic} (the chi square approximation),
#'   \code{df}, \code{p_value}, \code{n_subjects}, \code{n_levels}, and
#'   \code{method}.
#'
#' @template fitted_table_value
#' @details Sphericity is the assumption that the variances of all pairwise
#'   differences among the \eqn{k} levels are equal, equivalently, that the
#'   covariance matrix \eqn{\Sigma_C} of any orthonormal set of \eqn{k - 1}
#'   contrasts among the levels is proportional to the identity. Mauchly's
#'   (1940) test statistic is
#'   \deqn{W = \frac{\det(\hat\Sigma_C)}{\bigl(\mathrm{tr}(\hat\Sigma_C) / (k -
#'   1)\bigr)^{k - 1}},}
#'   and the chi square approximation
#'   \deqn{X^2 = -\,m \,\log W \quad \mathrm{with}\ m = (n - 1) - \frac{2(k -
#'   1)^2 + (k - 1) + 2}{6\,(k - 1)}}
#'   has approximately \eqn{(k - 1)k/2 - 1} degrees of freedom under
#'   \eqn{H_0}. The reported \emph{p}-value uses Box's (1949) second-order
#'   correction, a weighted combination of the chi square tails on
#'   \eqn{(k - 1)k/2 - 1} and \eqn{(k - 1)k/2 + 3} degrees of freedom, which
#'   improves the first-order approximation in small samples; this matches
#'   \code{\link[stats]{mauchly.test}}.
#'
#'   When sphericity is rejected, the univariate \emph{F} test is liberal;
#'   correct using the Greenhouse--Geisser, Huynh--Feldt, or lower-bound
#'   epsilon adjustments via \code{\link{epsilon_corrections}} or directly
#'   via \code{\link{anova_within}}.
#'
#'   The test is only defined for \eqn{k \ge 3}; with \eqn{k = 2}, sphericity
#'   is trivially true and the function returns \code{W = 1, p = 1}.
#'
#'   When the scores have no error variation (every residual of the additive
#'   subjects-by-conditions
#'   model within 64 machine epsilons of the largest absolute score, the rule
#'   of \code{\link{icc}}), the covariance matrix of the
#'   contrasts is 0 and \eqn{W} is 0/0: \code{W}, \code{statistic}, and
#'   \code{p_value} are \code{NA}, with a warning of class
#'   \code{dmar_error_variance_zero}.
#'
#' @references
#' Mauchly, J. W. (1940). Significance test for sphericity of a normal
#'   \eqn{n}-variate distribution. \emph{Annals of Mathematical Statistics,
#'   11}(2), 204--209.
#'
#' Box, G. E. P. (1949). A general distribution theory for a class of
#'   likelihood criteria. \emph{Biometrika, 36}(3/4), 317--346.
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge. (See Chapter 11 for sphericity in within-subjects
#'   designs.)
#'
#' @examples
#' # Wide-format example: simulated within-subjects data with 4 levels.
#' set.seed(113)
#' Y <- matrix(rnorm(20*4), nrow = 20)
#' mauchly_test(Y)
#'
#' # Long-format example using built-in nlme::Orthodont (4 ages per subject).
#' mauchly_test(nlme::Orthodont,
#'   id = "Subject", time = "age",
#'   outcome = "distance"
#' )
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{epsilon_corrections}}, \code{\link{anova_within}}
#'
#' @keywords htest
#'
#' @family within-subjects analysis
#' @family hypothesis tests
#'
#' @export
#' @import stats
mauchly_test <- function(x, id = NULL, time = NULL, outcome = NULL) {
  Y <- .within_to_matrix(x, id, time, outcome)
  n <- nrow(Y)
  k <- ncol(Y)
  if (n < 3L) {
    .dmar_refuse_argument(
      "At least 3 subjects are required.",
      arg = NULL
    )
  }
  if (k < 2L) {
    .dmar_refuse_argument(
      "At least 2 within-subjects levels are required.",
      arg = NULL
    )
  }

  if (k == 2L) {
    # Sphericity is trivially true with two levels.
    return(.as_dmar_tbl(data.frame(
      W = 1, statistic = 0, df = 0, p_value = 1,
      n_subjects = n, n_levels = k,
      method = "Mauchly's test of sphericity",
      stringsAsFactors = FALSE
    )))
  }

  if (.within_zero_error(Y)) {
    .within_zero_error_warning("mauchly_test", c(
      "W is the ratio of the determinant of that matrix to a power of its ",
      "trace, 0/0 here, so W, the statistic, and the p-value are NA."
    ))
    q <- k - 1
    return(.as_dmar_tbl(data.frame(
      W = NA_real_, statistic = NA_real_, df = q*(q + 1)/2 - 1,
      p_value = NA_real_, n_subjects = n, n_levels = k,
      method = "Mauchly's test of sphericity",
      stringsAsFactors = FALSE
    )))
  }

  cc <- .within_contrast_cov(Y)
  S <- cc[["S"]]
  q <- k - 1
  W <- as.numeric(det(S)/((sum(diag(S))/q)^q))
  W <- max(W, .Machine[["double.eps"]])
  m <- (n - 1) - (2*(q^2) + q + 2)/(6*q)
  Xsq <- (-m)*log(W)
  df <- q*(q + 1)/2 - 1
  # Box's (1949) second-order chi square approximation, as used by
  # stats::mauchly.test: the tail probability is a weighted combination of
  # chi square tails on df and df + 4 degrees of freedom, with weight w2. The
  # first-order term alone (Pr1) is biased for small samples; the w2 term is
  # the higher-order correction. Here m = (n - 1) rho is the Bartlett-type
  # multiplier, so R's (n rho q)^2 becomes (m q)^2.
  w2 <- (q + 2)*(q - 1)*(q - 2)*(2*(q^3) + 6*(q^2) + 3*k + 2)/
    (288*((m*q)^2))
  Pr1 <- stats::pchisq(Xsq, df = df, lower.tail = FALSE)
  Pr2 <- stats::pchisq(Xsq, df = df + 4, lower.tail = FALSE)
  p <- Pr1 + w2*(Pr2 - Pr1)

  out <- data.frame(
    W = W,
    statistic = Xsq,
    df = df,
    p_value = p,
    n_subjects = n,
    n_levels = k,
    method = "Mauchly's test of sphericity",
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  .as_dmar_tbl(out)
}
