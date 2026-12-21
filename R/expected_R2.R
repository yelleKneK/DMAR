#' Expected Value of the Squared Multiple Correlation Coefficient
#'
#' @description
#' Computes the expected value of the observed squared multiple correlation
#' coefficient under joint multivariate normal sampling of the outcome and
#' predictors, given the population squared multiple correlation coefficient,
#' the sample size, and the number of predictors. The sample \eqn{R^2} is a
#' positively biased estimator of its population value, and the expected value
#' quantifies how large that bias is for a particular design.
#'
#' @param true_R2 Population squared multiple correlation coefficient,
#'   \eqn{\rho^2}, the value at which the expected value is evaluated
#' @param N Sample size
#' @param p The number of predictor variables
#'
#' @details
#' The expectation uses the Gauss hypergeometric function described by
#' Stuart, Ord, and Arnold (1999, section 28).
#' \code{\link{ss_aipe_R2}} uses this value to locate the interval when it
#' plans for either predictor design. The conditional mean given a fixed
#' predictor matrix depends on the noncentrality of its regression test.
#'
#' @return
#' A 1-row \code{data.frame} with columns \code{term} and \code{value}.
#' The \code{term} value is \code{"expected_R2"} and \code{value} is the
#' expected value of \eqn{R^2} under random sampling, as
#' \code{\link{var_R2}} reports its variance in the row \code{var_R2}.
#'
#' @template fitted_table_value
#' @references
#' Kelley, K. (2008). Sample size planning for the squared multiple
#'   correlation coefficient: Accuracy in parameter estimation via narrow
#'   confidence intervals. \emph{Multivariate Behavioral Research, 43},
#'   524--555. \doi{10.1080/00273170802490632}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge. (See Chapter 3 on \eqn{R^2} as a model comparison
#'   effect size.)
#'
#' Olkin, I., & Pratt, J. W. (1958). Unbiased estimation of certain
#'   correlation coefficients. \emph{The Annals of Mathematical Statistics,
#'   29}(1), 201--211.
#'
#' Stuart, A., Ord, J. K., & Arnold, S. (1999). \emph{Kendall's advanced
#'   theory of statistics, volume 2A: Classical inference and the linear
#'   model} (6th ed.). Arnold.
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso
#' \code{\link{ss_aipe_R2}}, \code{\link{ci_R2}}, \code{\link{var_R2}}
#'
#'
#' @examples
#' expected_R2(0.5, 10, 5)
#' expected_R2(0.5, 25, 5)
#' expected_R2(0.5, 50, 5)
#' expected_R2(0.5, 100, 5)
#' expected_R2(0.5, 1000, 5)
#' expected_R2(0.5, 10000, 5)
#'
#' @export


expected_R2 <- function(true_R2, N, p) {
  .dmar_check_numbers("expected_R2", c("true_R2", "N"), required = c(
    "true_R2",
    "N"
  ))
  .dmar_check_positive("expected_R2", "N")
  # gsl::hyperg_2F1(1, 1, .5 * (N + 1), true_R2) is another way to obtain
  # this Gauss hypergeometric value; DMAR now computes it in base R (no GSL
  # system dependency) via .hyperg_2F1(), which also stays accurate as
  # true_R2 approaches 1. See R/R2_internals.R.
  value <- 1 - ((N - p - 1)/(N - 1))*(1 - true_R2)*.hyperg_2F1(
    1, 1,
    0.5*(N + 1), true_R2
  )
  value <- max(0, value)
  value <- min(value, 1)
  .as_dmar_tbl(data.frame(term = "expected_R2", value = value))
}
