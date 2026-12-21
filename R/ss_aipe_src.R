#' Sample Size Necessary for the Accuracy in Parameter Estimation Approach for a
#' Standardized Regression Coefficient of Interest
#'
#' @description
#' Plan total sample size for the mean width of a confidence interval for a
#' sample-standardized regression coefficient, or for the chance of obtaining
#' a sufficiently narrow interval when \code{assurance} is specified.
#' @param true_R2_Y_X Population value of the squared multiple correlation
#'   coefficient
#' @param true_R2_j_X_without_j Population value of the squared multiple
#'   correlation coefficient predicting the \emph{j}th predictor variable from
#'   the remaining \emph{p}-1 predictor variables
#' @param p The number of predictor variables
#' @param true_std_reg_coef_j Population value of the standardized regression
#'   coefficient for the \emph{j}th predictor variable (the predictor of
#'   interest)
#' @param width The desired width of the confidence interval
#' @param which_width Which width (\code{"Full"}, \code{"Lower"}, or
#'   \code{"Upper"}) the width refers to (at present, only \code{"Full"} can be
#'   specified)
#' @param true_sd_Y The population standard deviation of \emph{Y} (i.e., the
#'   dependent variable). It must be 1 (the default): the plan is for the
#'   standardized coefficient. Use \code{\link{ss_aipe_rc}} for the coefficient
#'   in the units of the data.
#' @param true_sd_X The population standard deviation of the \emph{j}th \emph{X}
#'   variable (i.e., the predictor variable of interest). It must be 1 (the
#'   default), as \code{true_sd_Y} must.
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
#' @inheritParams ss_aipe_rc conf_level
#' @param assurance Optional probability, greater than .5 and below one, that
#'   the realized full interval is no wider than \code{width}. The default
#'   \code{NULL} targets the mean full width over repeated studies.
#' @param noncentral \code{TRUE} (the default) plans for the noncentral
#'   \emph{t} interval for the standardized coefficient, the interval of
#'   \code{\link{ci_src}}; \code{FALSE} plans for the central \emph{t}
#'   interval of Kelley and Maxwell (2003, Equation 1), the estimate plus
#'   and minus the \emph{t} quantiles of its two tails times the standard error
#'   formed from the
#'   two sample squared multiple correlations.
#' @param method Use \code{"analytic"} (default) for calculation from
#'   the model or \code{"simulation"} to estimate the target from realized
#'   interval widths.
#' @param G Number of generated studies at each sample size for
#'   \code{method = "simulation"}. The default is 20,000 and the minimum is 100.
#'   The same underlying random draws are used across sample sizes.
#' @param seed Optional whole-number seed for the simulation. A supplied seed
#'   restores the caller's random-number state when the function returns.
#' @details
#' For the standardized coefficient, each simulated data set is standardized
#' with its own sample standard deviations. The noncentral interval inverts
#' the noncentral t distribution at the observed t statistic; its endpoints
#' use the sample-standardized standard error. Its nominal coverage relies
#' on treating the sample standard deviations as fixed in that standard
#' error (Kelley and Maxwell, 2003, pp. 315--316). The analytic mean-width
#' plan uses the width at the expected sample squared multiple correlations
#' and the population coefficient. The analytic noncentral assurance plan
#' repeats that calculation using a lower confidence limit of the model
#' squared multiple correlation. The analytic central assurance calculation
#' on sample-standardized data uses Kelley and Maxwell's Equation 3.
#' These published approximations can miss the requested mean or probability.
#' \code{\link{ss_aipe_src}} supports either interval on that standardized
#' scale.
#'
#' Simulation averages the realized widths for mean-width planning and counts
#' widths at or below the target for assurance. A full correlation structure
#' identifies the marginal outcome--predictor correlation. With summary
#' inputs alone the standardized interval can depend on an unknown marginal
#' correlation. For two predictors the search checks both admissible endpoints.
#' For three or more it checks 21 equally spaced admissible values and uses
#' the largest mean width or the smallest success probability on that grid.
#' The grid approximates the range of admissible populations. Validate a
#' final simulated plan under the intended correlation structure with an
#' independent seed. Assurance searches that evaluate the probability start
#' at the mean-width plan for the same method.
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
#' Kelley, K., & Maxwell, S. E. (2008). Sample size planning with
#'   applications to multiple regression: Power and accuracy for omnibus
#'   and targeted effects. In P. Alasuutari, L. Bickman, & J. Brannen
#'   (Eds.), \emph{The Sage handbook of social research methods}
#'   (pp. 166--192). Sage.
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027).
#'   \emph{Designing experiments and analyzing data: A model comparison
#'   perspective} (4th ed.). Routledge. (See Chapter 4 on individual
#'   comparisons of means and Chapter 6 on trend analysis.)
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @note
#' This function calls upon \code{\link{ss_aipe_reg_coef}} in DMAR, which
#' plans the coefficient in the units of the data by default, but has a
#' different naming scheme. See \code{\link{ss_aipe_reg_coef}} for more
#' details.
#'
#' @seealso
#' \code{\link{ss_aipe_src_sensitivity}}, \code{\link{ci_src}},
#' \code{\link{ci_reg_coef}}, \code{\link{ci_nc_t}},
#' \code{\link{ss_aipe_reg_coef}}, \code{\link{ss_aipe_rc}}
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
#' ss_aipe_src(
#'   width = 0.1, which_width = "Full", true_sd_Y = 1, true_sd_X = 1,
#'   true_cor_XX = true_cor_XX,
#'   true_cor_YX = true_cor_YX, which_predictor = 1, conf_level = 1 - 0.05
#' )
#'
#' # With an assurance of .85: the approximation with a lower confidence
#' # limit of the squared multiple correlation, and the plan found by
#' # simulation. G = 2000 keeps the example quick; a reported plan deserves
#' # the default G = 20000.
#' ss_aipe_src(
#'   width = 0.1, true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
#'   which_predictor = 1, assurance = 0.85
#' )
#' plan <- ss_aipe_src(
#'   width = 0.1, which_width = "Full", true_sd_Y = 1, true_sd_X = 1,
#'   true_cor_XX = true_cor_XX,
#'   true_cor_YX = true_cor_YX, which_predictor = 1, conf_level = 1 - 0.05,
#'   assurance = 0.85, method = "simulation",
#'   G = 2000, seed = 113
#' )
#' plan
#' attr(plan, "assurance_mc_se")
#'
#' # The central t interval of Kelley and Maxwell (2003, Equation 1): the
#' # plan without assurance, and with an assurance of .85 by their chi
#' # square approximation and by simulation.
#' ss_aipe_src(
#'   width = 0.1, true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
#'   which_predictor = 1, noncentral = FALSE
#' )
#' ss_aipe_src(
#'   width = 0.1, true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
#'   which_predictor = 1, noncentral = FALSE, assurance = 0.85
#' )
#' ss_aipe_src(
#'   width = 0.1, true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
#'   which_predictor = 1, noncentral = FALSE, assurance = 0.85,
#'   method = "simulation", G = 2000, seed = 113
#' )
#'
#' @keywords design
#'
#' @seealso \code{\link{design_consequences}} for what a chosen design delivers:
#'   power, the Type S (sign) and Type M (exaggeration) errors of the
#'   significance filter, and the expected confidence interval width.
#'
#' @export


ss_aipe_src <- function(
  true_R2_Y_X = NULL, true_R2_j_X_without_j = NULL,
  p = NULL,
  true_std_reg_coef_j = NULL, width, which_width = "Full",
  true_sd_Y = 1, true_sd_X = 1, true_cor_XX = NULL,
  true_cor_YX = NULL, which_predictor = NULL,
  alpha_lower = NULL, alpha_upper = NULL,
  conf_level = 0.95, assurance = NULL, noncentral = TRUE,
  method = "analytic",
  G = 20000L, seed = NULL
) {
  .dmar_check_seed(seed)
  .dmar_check_conf_level(conf_level, null_ok = TRUE)
  if (!missing(width)) .dmar_check_width(width)
  .dmar_check_assurance_single(assurance)
  .dmar_check_numbers("ss_aipe_src", c(
    "true_sd_Y", "true_sd_X",
    "which_predictor"
  ))
  if (!is.logical(noncentral) || length(noncentral) != 1L || is.na(
    noncentral
  )) {
    .dmar_refuse_argument(c(
      "'noncentral' must be TRUE (the noncentral t interval for the ",
      "standardized coefficient) or FALSE (the central t interval, Kelley ",
      "and Maxwell, 2003, Equation 1)."
    ), arg = "noncentral", value = noncentral)
  }
  method <- .ss_aipe_method(method, "ss_aipe_src")
  if (method == "simulation") {
    G <- .dmar_check_count(G, "G", min = 100L)
    .dmar_local_seed(seed)
  } else if (!missing(G)) {
    .dmar_refuse_argument("Supply method = 'simulation' to use 'G'.", arg = "G")
  }
  # The plan is for the standardized coefficient, so both standard
  # deviations are 1.
  for (nm in c("true_sd_Y", "true_sd_X")) {
    v <- get(nm)
    if (!is.null(v) && !isTRUE(all.equal(as.numeric(v), 1))) {
      .dmar_refuse_argument(
        c(
          "'", nm, "' must be 1: ss_aipe_src() plans for the standardized ",
          "coefficient, whose scale has unit standard deviations. For the ",
          "coefficient in the units of the data use ss_aipe_rc()."
        ),
        arg = nm, value = v
      )
    }
  }
  .reg_coef_in_wrapper_names(
    .ss_aipe_reg_coef_plan(
      true_R2_Y_X = true_R2_Y_X, true_R2_j_X_without_j =
        true_R2_j_X_without_j, p = p, true_reg_coef_j = true_std_reg_coef_j,
      width = width, which_width = which_width, true_sd_Y = true_sd_Y,
      true_sd_X = true_sd_X,
      true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX, which_predictor =
        which_predictor, noncentral = noncentral,
      alpha_lower = alpha_lower, alpha_upper = alpha_upper,
      conf_level = conf_level,
      assurance = assurance, method = method, G = G, standardized = TRUE
    ),
    c(
      true_reg_coef_j = "true_std_reg_coef_j", ss_aipe_reg_coef =
        "ss_aipe_src"
    )
  )
}
