#' Sample Size Necessary for the Accuracy in Parameter Estimation Approach for
#' an Unstandardized Regression Coefficient of Interest
#'
#' @description
#' Plan the total sample size for the ordinary central t interval around a
#' regression slope in the units of the data. Both methods target its mean
#' width or the probability that its width meets the requested limit.
#' @param true_R2_Y_X Population value of the squared multiple correlation
#'   coefficient
#' @param true_R2_j_X_without_j Population value of the squared multiple
#'   correlation coefficient predicting the \emph{j}th predictor variable from
#'   the remaining \emph{p}-1 predictor variables
#' @param p The number of predictor variables
#' @param true_reg_coef_j The population regression coefficient for the
#'   \emph{j}th predictor variable (i.e., the predictor of interest), in the
#'   units \code{true_sd_Y} and \code{true_sd_X} describe: the standardized
#'   coefficient times \code{true_sd_Y / true_sd_X}. On the
#'   covariance structure path it may be left out; when it is given it must
#'   equal that value (see \code{\link{ss_aipe_reg_coef}})
#' @param width The desired width of the confidence interval
#' @param which_width Which Width (\code{"Full"}, \code{"Lower"}, or
#'   \code{"Upper"}) the width refers to (at present, only \code{"Full"} can be
#'   specified)
#' @param true_sd_Y The population standard deviation of \emph{Y} (i.e., the
#'   dependent variable)
#' @param true_sd_X The population standard deviation of the \emph{j}th \emph{X}
#'   variable (i.e., the predictor variable of interest)
#' @param true_cor_XX Population correlation matrix for the \emph{p} predictor
#'   variables
#' @param true_cor_YX Population \emph{p} length vector of correlation between
#'   the dependent variable (\emph{Y}) and the \emph{p} independent variables
#' @param which_predictor Identifies which of the \emph{p} predictors is of
#'   interest
#' @param alpha_lower Type I error rate for the lower confidence interval limit,
#'   at least 1e-9 and at most .5; a tail area
#'   below 1e-9 is refused, as in \code{\link{ss_aipe_reg_coef}}
#' @param alpha_upper Type I error rate for the upper confidence interval limit,
#'   at least 1e-9 and at most .5
#' @param conf_level Nominal confidence level (default \code{0.95}) for the
#'   computed interval; a level above .999999998, whose tail areas are below
#'   1e-9, is refused.
#'   A numeric level must be greater than 0 and less than 1.
#' @param assurance Optional probability, greater than .5 and below one, that
#'   the realized full interval is no wider than \code{width}. The default
#'   \code{NULL} targets the mean full width over repeated studies.
#' @param method Use \code{"analytic"} (default) for calculation from
#'   the model or \code{"simulation"} to estimate the target from realized
#'   interval widths.
#' @param G Number of generated studies at each sample size for
#'   \code{method = "simulation"}. The default is 20,000 and the minimum is 100.
#'   The same underlying random draws are used across sample sizes.
#' @param seed Optional whole-number seed for the simulation. A supplied seed
#'   restores the caller's random-number state when the function returns.
#' @details
#' For the usual central t interval, assume independent observations from a
#' multivariate normal population, random predictors, and independent normal
#' errors of constant variance. Let \eqn{\nu=N-p-1}, and let
#' \eqn{K=(\sigma_Y/\sigma_{X_j})^2(1-\rho^2_Y)/(1-\rho^2_j)}, where
#' \eqn{\rho^2_j} is the squared multiple correlation of the target predictor
#' with the other predictors. Write \eqn{q} for the sum of the two positive t
#' critical values. The realized full width is distributed as
#' \eqn{q\sqrt{K F/(\nu+1)}}, with
#' \eqn{F\sim F_{\nu,\nu+1}}. Its exact mean is \eqn{q\sqrt{K/\nu}}.
#' The analytic assurance calculation evaluates the F distribution function.
#' Simulation draws from this same width distribution. Inference conditional
#' on a particular fixed predictor matrix has a different width distribution.
#' The assurance search starts at the mean-width plan from the chosen method.
#' See \code{\link{ss_aipe_reg_coef}} for the inputs and the assumptions.
#' @return A fitted table with the total sample size in the \code{necessary_N}
#'   row. Assurance plans include \code{assurance} and
#'   \code{assurance_attained}. A published approximation that does not evaluate
#'   the probability reports \code{NA}. Simulated plans also report \code{G}. A
#'   simulated mean-width plan reports \code{mean_ci_width} and its Monte Carlo
#'   standard error in the \code{mean_width_mc_se} attribute. For assured
#'   simulations the standard error is in \code{assurance_mc_se}. The
#'   \code{planning_method} attribute records the computation. The
#'   \code{assurance_method} and \code{assurance_probability} attributes are
#'   retained on assurance plans.
#' @template fitted_table_value
#' @references
#' Kelley, K., & Maxwell, S. E. (2003). Sample size for multiple
#'   regression: Obtaining regression coefficients that are accurate,
#'   not simply significant. \emph{Psychological Methods, 8}(3),
#'   305--321. \doi{10.1037/1082-989X.8.3.305}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027).
#'   \emph{Designing experiments and analyzing data: A model comparison
#'   perspective} (4th ed.). Routledge. (See Chapter 4 on individual
#'   comparisons of means and Chapter 6 on trend analysis.)
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @note
#' This function calls upon \code{ss_aipe_reg_coef} in DMAR but has a different
#' naming scheme.
#' See \code{ss_aipe_reg_coef} for more details.
#'
#' @seealso
#' \code{\link{ss_aipe_reg_coef_sensitivity}}, \code{\link{ci_nc_t}},
#' \code{\link{ss_aipe_reg_coef}}, \code{\link{ss_aipe_src}}
#'
#' @examples
#' # Exchangeable correlation structure
#' true_cor_YX <- c(0.3, 0.3, 0.3, 0.3, 0.3)
#' true_cor_XX <- rbind(
#'   c(1, 0.5, 0.5, 0.5, 0.5), c(0.5, 1, 0.5, 0.5, 0.5), c(
#'     0.5, 0.5, 1, 0.5,
#'     0.5
#'   ),
#'   c(0.5, 0.5, 0.5, 1, 0.5), c(0.5, 0.5, 0.5, 0.5, 1)
#' )
#'
#' ss_aipe_rc(
#'   width = 0.1, which_width = "Full", true_sd_Y = 1, true_sd_X = 1,
#'   true_cor_XX = true_cor_XX,
#'   true_cor_YX = true_cor_YX, which_predictor = 1, conf_level = 1 - 0.05
#' )
#'
#' # The smallest N at which the interval is no wider than .1 with
#' # probability at least .85; the last row is that probability.
#' ss_aipe_rc(
#'   width = 0.1, which_width = "Full", true_sd_Y = 1, true_sd_X = 1,
#'   true_cor_XX = true_cor_XX,
#'   true_cor_YX = true_cor_YX, which_predictor = 1, conf_level = 1 - 0.05,
#'   assurance = 0.85
#' )
#'
#' # In the units of the data (Y with standard deviation 10, the predictor
#' # with standard deviation 2), a width of .1 * 10 / 2 gives the same plan.
#' ss_aipe_rc(
#'   width = 0.5, true_sd_Y = 10, true_sd_X = 2, true_cor_XX = true_cor_XX,
#'   true_cor_YX = true_cor_YX, which_predictor = 1, assurance = 0.85
#' )
#'
#' @keywords design
#'
#' @seealso \code{\link{design_consequences}} for what a chosen design delivers:
#'   power, the Type S (sign) and Type M (exaggeration) errors of the
#'   significance filter, and the expected confidence interval width.
#'
#' @export


ss_aipe_rc <- function(
  true_R2_Y_X = NULL, true_R2_j_X_without_j = NULL,
  p = NULL, true_reg_coef_j = NULL, width, which_width = "Full",
  true_sd_Y = 1, true_sd_X = 1, true_cor_XX = NULL,
  true_cor_YX = NULL, which_predictor = NULL,
  alpha_lower = NULL,
  alpha_upper = NULL, conf_level = 0.95, assurance = NULL,
  method = "analytic", G = 20000L, seed = NULL
) {
  .dmar_check_conf_level(conf_level, null_ok = TRUE)
  if (!missing(width)) .dmar_check_width(width)
  .dmar_check_assurance_single(assurance)
  .dmar_check_numbers("ss_aipe_rc", c(
    "true_sd_Y", "true_sd_X",
    "which_predictor"
  ))
  method <- .ss_aipe_method(method, "ss_aipe_rc")
  if (method == "analytic" && !missing(G)) {
    .dmar_refuse_argument("Supply method = 'simulation' to use 'G'.", arg = "G")
  }
  .dmar_check_seed(seed)
  if (method == "simulation") {
    G <- .dmar_check_count(G, "G", min = 100L)
    .dmar_local_seed(seed)
  }
  # The engine's conditions are stated in this function's name.
  .reg_coef_in_wrapper_names(
    .ss_aipe_reg_coef_plan(
      true_R2_Y_X = true_R2_Y_X, true_R2_j_X_without_j = true_R2_j_X_without_j,
      p = p, true_reg_coef_j = true_reg_coef_j, width = width,
      which_width = which_width, true_sd_Y = true_sd_Y, true_sd_X = true_sd_X,
      true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
      which_predictor = which_predictor, noncentral = FALSE,
      alpha_lower = alpha_lower, alpha_upper = alpha_upper,
      conf_level = conf_level, assurance = assurance, method = method,
      G = G, standardized = FALSE
    ),
    c(ss_aipe_reg_coef = "ss_aipe_rc")
  )
}
