#' Greenhouse--Geisser, Huynh--Feldt, and Lower-Bound Epsilon Corrections
#'
#' Computes the three standard sphericity-correction factors for the
#' univariate within-subjects \emph{F} test. When sphericity holds, all three
#' equal 1; departures from sphericity reduce them, deflating the effective
#' degrees of freedom and thus tempering the inflated Type I error rate of
#' the unadjusted univariate test.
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
#' @return A \code{data.frame} with columns \code{epsilon_method}
#'   (\code{"Greenhouse-Geisser"}, \code{"Huynh-Feldt"}, \code{"lower_bound"})
#'   and \code{epsilon} (the correction factor in \eqn{[1/(k-1), 1]}).
#'
#' @template fitted_table_value
#' @details For an \eqn{(k - 1) \times (k - 1)} covariance matrix
#'   \eqn{\hat\Sigma_C} of orthonormal contrasts among the \eqn{k} repeated
#'   measurements (with eigenvalues \eqn{\lambda_1, \ldots, \lambda_{k-1}}):
#'   \deqn{\hat\varepsilon_{\mathrm{GG}} = \frac{(\sum \lambda_i)^2}{(k -
#'   1)\,\sum \lambda_i^2},}
#'   \deqn{\hat\varepsilon_{\mathrm{HF}} = \min\!\Bigl(1,\ \frac{n(k -
#'   1)\hat\varepsilon_{\mathrm{GG}} - 2}{(k - 1)\bigl(n - 1 - (k -
#'   1)\hat\varepsilon_{\mathrm{GG}}\bigr)}\Bigr),}
#'   \deqn{\hat\varepsilon_{\mathrm{LB}} = \frac{1}{k - 1}.}
#'   The Greenhouse--Geisser \eqn{\hat\varepsilon} tends to be conservative;
#'   the Huynh--Feldt correction adjusts upward to be (approximately)
#'   unbiased; the lower bound is the worst-case adjustment.
#'
#'   With \eqn{k = 2} every epsilon is 1. When the scores have
#'   no error variation (every residual of the additive subjects-by-conditions
#'   model within 64 machine epsilons of the largest absolute score, the rule
#'   of \code{\link{icc}}), the covariance matrix is 0 and the
#'   Greenhouse--Geisser and Huynh--Feldt epsilons, ratios of its eigenvalues,
#'   are 0/0 and \code{NA}, with a warning of class
#'   \code{dmar_error_variance_zero}; the lower bound remains.
#'
#' @references
#' Greenhouse, S. W., & Geisser, S. (1959). On methods in the analysis of
#'   profile data. \emph{Psychometrika, 24}(2), 95--112.
#'
#' Huynh, H., & Feldt, L. S. (1976). Estimation of the Box correction for
#'   degrees of freedom from sample data in randomized block and split-plot
#'   designs. \emph{Journal of Educational Statistics, 1}(1), 69--82.
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge.
#'
#' @examples
#' set.seed(113)
#' Y <- matrix(rnorm(20*4), nrow = 20)
#' epsilon_corrections(Y)
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{mauchly_test}}, \code{\link{anova_within}}
#'
#' @keywords htest
#'
#' @family within-subjects analysis
#'
#' @export
#' @import stats
epsilon_corrections <- function(x, id = NULL, time = NULL, outcome = NULL) {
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

  cc <- .within_contrast_cov(Y)
  S <- cc[["S"]]
  lam <- eigen(S, symmetric = TRUE, only.values = TRUE)[["values"]]
  q <- k - 1

  if (q == 1L) {
    # With one contrast every epsilon is 1, whatever its variance.
    eps_gg <- 1
    eps_hf <- 1
  } else if (.within_zero_error(Y)) {
    .within_zero_error_warning("epsilon_corrections", c(
      "The Greenhouse-Geisser and Huynh-Feldt epsilons are ratios of its ",
      "eigenvalues, 0/0 here, and are NA; the lower bound epsilon = 1/",
      q, " remains valid."
    ))
    eps_gg <- NA_real_
    eps_hf <- NA_real_
  } else if (n - 1 < q) {
    # The contrast covariance matrix has rank at most n - 1 < q, so the
    # sample epsilon is bounded above by (n - 1)/q regardless of the
    # population epsilon: an artifact of rank deficiency, not an
    # estimate. Decline to estimate, as in anova_within_two_way(); the
    # a priori lower bound 1/q needs nothing from S and remains valid
    # (Maxwell, Delaney, & Kelley, 2027, Sections 11.9.1 and 11.9.2).
    .dmar_warn(c(
      "With n = ", n, " subjects and ", k, " levels, n - 1 < ",
      q, " so the contrast covariance matrix is singular and the ",
      "Greenhouse-Geisser and Huynh-Feldt epsilons cannot be ",
      "estimated; their rows are NA. The lower bound epsilon = 1/",
      q, " remains valid."
    ), "result_qualified")
    eps_gg <- NA_real_
    eps_hf <- NA_real_
  } else {
    eps_gg <- ((sum(lam))^2)/(q*sum(lam^2))
    hf_num <- n*q*eps_gg - 2
    hf_den <- q*(n - 1 - q*eps_gg)
    eps_hf <- if (hf_den == 0) NA_real_ else min(1, hf_num/hf_den)
  }
  eps_lb <- 1/q

  out <- data.frame(
    epsilon_method = c("Greenhouse-Geisser", "Huynh-Feldt", "lower_bound"),
    epsilon = c(eps_gg, eps_hf, eps_lb),
    stringsAsFactors = FALSE
  )
  .as_dmar_tbl(out)
}
