#' Sample Size Planning for a Single Regression Coefficient (AIPE)
#'
#' @description
#' Plan total sample size for an interval for a regression coefficient under
#' random multivariate-normal sampling. The default plans for the mean width
#' of the ordinary slope interval in the units of the data. Supply
#' \code{assurance} to target the chance that a realized interval meets the
#' requested width, or \code{noncentral = TRUE} for the standardized slope.
#' @param true_R2_Y_X Population value of \eqn{\rho^2_{Y \cdot X_1, \ldots,
#'   X_p}},
#'   the squared multiple correlation of the outcome \emph{Y} with all
#'   \emph{p} predictors.
#' @param true_R2_j_X_without_j Population value of
#'   \eqn{\rho^2_{X_j \cdot X_{-j}}}, the squared multiple correlation when
#'   the \emph{j}th predictor is regressed on the remaining \eqn{p - 1}
#'   predictors. Quantifies the multicollinearity faced by the targeted
#'   coefficient.
#' @param p The number of predictor variables.
#' @param true_reg_coef_j Population value \eqn{\beta_j} of the
#'   regression coefficient for the \emph{j}th predictor, the predictor of
#'   interest, on the scale \code{true_sd_Y} and \code{true_sd_X} describe:
#'   with both 1 it is the standardized coefficient, and otherwise the
#'   unstandardized one, the standardized coefficient times
#'   \code{true_sd_Y / true_sd_X} (Kelley & Maxwell, 2003, p. 316);
#'   \eqn{b_j} is its sample estimate. On the covariance structure path it
#'   may be left out; when it is given it must equal the coefficient the
#'   correlations imply on that scale.
#' @param width Desired (full) width of the two-sided confidence interval
#'   on \eqn{\beta_j}.
#' @param which_width Which portion of the confidence interval
#'   \code{width} refers to. Only \code{"Full"} (or an abbreviation of
#'   it, such as \code{"F"}) is currently implemented; \code{"Lower"},
#'   \code{"Upper"}, and their abbreviations are refused.
#' @param true_sd_Y Population standard deviation of \emph{Y}, which with
#'   \code{true_sd_X} sets the scale of the coefficient and of \code{width}.
#' @param true_sd_X Population standard deviation of the \emph{j}th predictor.
#' @param true_cor_XX Population correlation matrix for the \emph{p} predictor
#'   variables. If supplied with \code{true_cor_YX}, \code{true_R2_Y_X} and
#'   \code{true_R2_j_X_without_j} are derived from the covariance structure.
#'   With one predictor it is \code{matrix(1)} (or the number 1), and
#'   \code{p} and \code{which_predictor} are then 1 when not given.
#' @param true_cor_YX Length-\emph{p} vector of population correlations between
#'   \emph{Y} and the \emph{p} predictors.
#' @param which_predictor Which of the \emph{p} predictors is the targeted
#'   coefficient.
#' @param noncentral If \code{TRUE}, plans for the noncentral \emph{t}
#'   interval for the standardized coefficient (Kelley, 2007a), the interval
#'   of \code{\link{ci_src}}. If \code{FALSE} (the default), plans for the
#'   central \emph{t} interval for the coefficient in the units of the
#'   data, the interval of \code{\link{ci_rc}}, even when both standard
#'   deviations are 1; the central interval for the standardized
#'   coefficient is planned by \code{\link{ss_aipe_src}} with
#'   \code{noncentral = FALSE}. The noncentral path requires
#'   \code{true_sd_Y = true_sd_X = 1} (\emph{i.e.}, a standardized solution).
#' @param alpha_lower Type I error rate for the lower confidence limit,
#'   at least 1e-9 and at most .5. A tail area below 1e-9 is refused: the
#'   noncentral \emph{t} limits lose accuracy there, and the central plan
#'   keeps the same floor.
#' @param alpha_upper Type I error rate for the upper confidence limit,
#'   at least 1e-9 and at most .5.
#' @param conf_level Nominal confidence level (i.e., \eqn{1 - \alpha}, where
#'   \eqn{\alpha} is the Type I error rate). Default \code{0.95}. Mutually
#'   exclusive with \code{alpha_lower} and \code{alpha_upper}. A level above
#'   .999999998, whose tail areas are below 1e-9, is refused.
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
#' \strong{Calling conventions.} The function offers several mutually
#' exclusive ways to supply the population information needed to plan
#' \eqn{N}; the user picks the one most aligned with their available
#' planning values. Specify exactly one of:
#' \itemize{
#'   \item \emph{Covariance structure path.} Supply \code{true_cor_XX} and
#'     \code{true_cor_YX} along with \code{which_predictor}. The function
#'     derives \eqn{\rho^2_{Y \cdot X}} and
#'     \eqn{\rho^2_{X_j \cdot X_{-j}}} (the values of \code{true_R2_Y_X}
#'     and \code{true_R2_j_X_without_j}) from the covariance structure, and
#'     the population coefficient \eqn{\beta_j}, the \emph{j}th element of
#'     \eqn{R_{XX}^{-1} r_{XY}} (\eqn{R_{XX}} is \code{true_cor_XX} and
#'     \eqn{r_{XY}} is \code{true_cor_YX}) times
#'     \code{true_sd_Y / true_sd_X}, against which a supplied
#'     \code{true_reg_coef_j} is checked.
#'   \item \emph{Squared multiple correlations path.} Supply
#'     \code{true_R2_Y_X}, \code{true_R2_j_X_without_j}, \code{p}, and
#'     \code{true_reg_coef_j} directly when the user already has these planning
#'     values
#'     from prior research and does not need to specify the full
#'     covariance structure.
#'   \item \emph{Standardized solution.} For the \code{noncentral = TRUE}
#'     path, set \code{true_sd_Y = true_sd_X = 1}; the result returns the
#'     standardized regression coefficient sample size.
#' }
#'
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
#'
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
#' Kelley, K. (2007a). Confidence intervals for standardized effect sizes:
#'   Theory, application, and implementation. \emph{Journal of Statistical
#'   Software, 20}(8), 1--24. \doi{10.18637/jss.v020.i08}
#'
#' Kelley, K. (2007b). Methods for the behavioral, educational, and
#'   social sciences: An R package. \emph{Behavior Research Methods,
#'   39}(4), 979--984. \doi{10.3758/BF03192993}
#'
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
#' Maxwell, S. E., Kelley, K., & Rausch, J. R. (2008). Sample size planning
#'   for statistical power and accuracy in parameter estimation.
#'   \emph{Annual Review of Psychology, 59}, 537--563.
#'   \doi{10.1146/annurev.psych.59.103006.093735}
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso
#' \code{\link{ss_aipe_reg_coef_sensitivity}}, \code{\link{ci_nc_t}}
#'
#' @examples
#' # 1. Covariance structure path: supply the population correlation
#' #    matrix and the population YX cross-correlations. Five predictors
#' #    in an exchangeable structure (all pairwise correlations 0.5,
#' #    all Y-X correlations 0.3).
#' true_cor_YX <- c(0.3, 0.3, 0.3, 0.3, 0.3)
#' true_cor_XX <- rbind(
#'   c(1, 0.5, 0.5, 0.5, 0.5), c(0.5, 1, 0.5, 0.5, 0.5),
#'   c(0.5, 0.5, 1, 0.5, 0.5), c(0.5, 0.5, 0.5, 1, 0.5),
#'   c(0.5, 0.5, 0.5, 0.5, 1)
#' )
#'
#' # Closed-form (central t) planning, targeting the first predictor's
#' # standardized coefficient.
#' ss_aipe_reg_coef(
#'   width = 0.10, which_width = "Full",
#'   true_sd_Y = 1, true_sd_X = 1,
#'   true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
#'   which_predictor = 1, noncentral = FALSE,
#'   conf_level = 0.95
#' )
#'
#' # With an assurance of .85: the smallest N at which the realized
#' # interval is no wider than 0.10 with probability at least .85. The
#' # last row is that probability at the returned N, computed exactly.
#' ss_aipe_reg_coef(
#'   width = 0.10, which_width = "Full",
#'   true_sd_Y = 1, true_sd_X = 1,
#'   true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
#'   which_predictor = 1, noncentral = FALSE,
#'   conf_level = 0.95, assurance = 0.85
#' )
#'
#' # The noncentral t interval for the standardized coefficient. Required
#' # N differs at small to moderate samples.
#' ss_aipe_reg_coef(
#'   width = 0.10, which_width = "Full",
#'   true_sd_Y = 1, true_sd_X = 1,
#'   true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
#'   which_predictor = 1, noncentral = TRUE,
#'   conf_level = 0.95
#' )
#'
#' # With assurance its default plan is the approximation that MBESS uses,
#' # which does not compute the probability it attains; by simulation, the
#' # smallest N at which the estimated probability is at least .85. G = 2000
#' # keeps the example quick; a reported plan deserves the default G = 20000.
#' ss_aipe_reg_coef(
#'   width = 0.10, true_cor_XX = true_cor_XX,
#'   true_cor_YX = true_cor_YX, which_predictor = 1,
#'   noncentral = TRUE, assurance = 0.85
#' )
#' plan <- ss_aipe_reg_coef(
#'   width = 0.10, true_cor_XX = true_cor_XX,
#'   true_cor_YX = true_cor_YX, which_predictor = 1,
#'   noncentral = TRUE, assurance = 0.85,
#'   method = "simulation",
#'   G = 2000, seed = 113
#' )
#' plan
#' attr(plan, "assurance_mc_se")
#'
#' # 2. Squared multiple correlations path: when the user has planning
#' #    values for true_R2_Y_X and true_R2_j_X_without_j directly (e.g.,
#' #    from a prior power analysis), without specifying the full
#' #    covariance structure. true_reg_coef_j is required on this path.
#' ss_aipe_reg_coef(
#'   true_R2_Y_X = 0.30, true_R2_j_X_without_j = 0.20,
#'   p = 5, true_reg_coef_j = 0.25,
#'   width = 0.15, which_width = "Full",
#'   true_sd_Y = 1, true_sd_X = 1,
#'   noncentral = FALSE, conf_level = 0.95
#' )
#'
#' # 3. One predictor: its correlation matrix is matrix(1), and p and
#' #    which_predictor follow from it.
#' ss_aipe_reg_coef(width = 0.20, true_cor_XX = matrix(1), true_cor_YX = 0.4)
#'
#' @keywords design
#'
#' @seealso \code{\link{design_consequences}} for what a chosen design delivers:
#'   power, the Type S (sign) and Type M (exaggeration) errors of the
#'   significance filter, and the expected confidence interval width.
#'
#' @export


ss_aipe_reg_coef <- function(
  true_R2_Y_X = NULL, true_R2_j_X_without_j = NULL,
  p = NULL,
  true_reg_coef_j = NULL, width,
  which_width = "Full", true_sd_Y = 1,
  true_sd_X = 1,
  true_cor_XX = NULL, true_cor_YX = NULL,
  which_predictor = NULL, noncentral = FALSE,
  alpha_lower = NULL, alpha_upper = NULL,
  conf_level = 0.95,
  assurance = NULL,
  method = "analytic",
  G = 20000L, seed = NULL
) {
  .dmar_check_seed(seed)
  .dmar_check_conf_level(conf_level, null_ok = TRUE)
  if (!missing(width)) .dmar_check_width(width)
  .dmar_check_assurance_single(assurance)
  .dmar_check_numbers("ss_aipe_reg_coef", c(
    "true_sd_Y", "true_sd_X",
    "which_predictor"
  ))
  .dmar_check_flag(noncentral, "noncentral")
  method <- .ss_aipe_method(method, "ss_aipe_reg_coef")
  if (method == "simulation") {
    G <- .dmar_check_count(G, "G", min = 100L)
    .dmar_local_seed(seed)
  } else if (!missing(G)) {
    .dmar_refuse_argument("Supply method = 'simulation' to use 'G'.", arg = "G")
  }
  .ss_aipe_reg_coef_plan(
    true_R2_Y_X = true_R2_Y_X, true_R2_j_X_without_j = true_R2_j_X_without_j,
    p = p, true_reg_coef_j = true_reg_coef_j, width = width,
    which_width = which_width, true_sd_Y = true_sd_Y, true_sd_X = true_sd_X,
    true_cor_XX = true_cor_XX, true_cor_YX = true_cor_YX,
    which_predictor = which_predictor, noncentral = noncentral,
    alpha_lower = alpha_lower, alpha_upper = alpha_upper,
    conf_level = conf_level, assurance = assurance, method = method, G = G,
    standardized = noncentral
  )
}

.ss_aipe_reg_coef_plan <- function(true_R2_Y_X, true_R2_j_X_without_j, p,
                                   true_reg_coef_j, width, which_width,
                                   true_sd_Y, true_sd_X, true_cor_XX,
                                   true_cor_YX, which_predictor, noncentral,
                                   alpha_lower, alpha_upper, conf_level,
                                   assurance, method, G, standardized) {
  # A single predictor: a 1 x 1 'true_cor_XX' (or a single number) is
  # enough to set p = 1 on the covariance structure path.
  if (is.null(p) && !is.null(true_cor_XX) && length(true_cor_XX) == 1L) p <- 1
  if (!is.null(p)) {
    if (p == 1) {
      if (!is.null(true_cor_XX)) true_cor_XX <- as.matrix(true_cor_XX)
      if (!is.null(true_cor_YX)) true_cor_YX <- as.matrix(true_cor_YX)
      if (!is.null(true_R2_j_X_without_j)) {
        if (true_R2_j_X_without_j != 0) {
          .dmar_refuse_argument(
            base::c(
              "With p = 1 there is no other predictor, so 'true_R2_j_X_",
              "without_j' must be 0."
            ),
            arg = "true_R2_j_X_without_j"
          )
        }
      }
      if (!is.null(true_cor_XX)) {
        # dim() is a vector of two, so the comparison is of the whole
        # dimension, not elementwise inside if().
        if (!identical(dim(true_cor_XX), c(1L, 1L))) {
          .dmar_refuse_argument(
            base::c(
              "With p = 1, 'true_cor_XX' must be a 1 x 1 matrix (the ",
              "correlation of the one predictor with itself)."
            ),
            arg = "true_cor_XX"
          )
        }
        if (is.null(true_cor_YX) || !identical(dim(true_cor_YX), c(1L, 1L))) {
          .dmar_refuse_argument(
            base::c(
              "With p = 1, 'true_cor_YX' must be a single correlation, ",
              "that of Y with the one predictor."
            ),
            arg = "true_cor_YX"
          )
        }
      }
      if (is.null(which_predictor)) which_predictor <- 1
    }
  }
  # Thanks to Jan Herman for the modification just above that lets p = 1 work.

  # The expected sample squared multiple correlation of a regression on p
  # predictors, as expected_R2() computes it: with p predictors for that of Y,
  # and with p - 1 for that of X_j on the other predictors, the regression whose
  # residual enters the standard error of b_j (with p = 1 there is no other
  # predictor, and the value is 0).
  Expected_R2 <- function(true_R2, N, p) {
    # gsl::hyperg_2F1(1, 1, 0.5 * (N + 1), true_R2) is another way to
    # obtain this 2F1 value; computed in base R via .hyperg_2F1() (no GSL
    # system dependency; see R/R2_internals.R).
    Value <- 1 - ((N - p - 1)/(N - 1))*(1 - true_R2)*
      .hyperg_2F1(1, 1, 0.5*(N + 1), true_R2)
    Value <- max(0, Value)
    Value
  }
  if (noncentral == TRUE && is.null(true_sd_X)) {
    true_sd_X <- 1
  }
  if (noncentral == TRUE && is.null(true_sd_Y)) {
    true_sd_Y <- 1
  }
  if (noncentral == TRUE && true_sd_Y != 1) {
    .dmar_refuse_argument(
      base::c(
        "Since you've specified 'noncentral=TRUE', all variances should ",
        "be one (your 'true_sd_Y' (i.e., the Y standard deviation) is ",
        "not one), for a standardized solution."
      ),
      arg = "true_sd_Y"
    )
  }
  if (noncentral == TRUE && true_sd_X != 1) {
    .dmar_refuse_argument(
      base::c(
        "Since you've specified 'noncentral=TRUE', all variances should ",
        "be one (your 'true_sd_X' (i.e., the X standard deviation) is ",
        "not one), for a standardized solution."
      ),
      arg = "true_sd_X"
    )
  }
  if (is.null(p) && is.null(true_cor_XX)) {
    .dmar_refuse_argument(
      "Since true_cor_XX is not specified, you must specify 'p'.",
      arg = "p"
    )
  }
  if (!is.null(true_cor_XX)) .reg_coef_check_rho(true_cor_XX)
  if (is.null(p) && !is.null(true_cor_XX)) {
    p <- dim(true_cor_XX)[1]
  }
  # Resolve abbreviations to the full width choice before planning
  # (R/which_width_internals.R).
  given_width <- which_width
  which_width <- .match_which_width(which_width)
  if (which_width != "Full") {
    .dmar_refuse_argument(
      c(
        "'which_width' must be \"Full\" (or an abbreviation of it, such as ",
        "\"F\"): only the plan for the full width of the confidence interval ",
        "is implemented. \"", given_width, "\" was given",
        if (given_width != which_width) {
          paste0(", which stands for \"", which_width, "\"")
        }, "."
      ),
      arg = "which_width", value = given_width
    )
  }
  if (is.null(conf_level)) {
    if (!is.numeric(alpha_lower) || !is.numeric(alpha_upper)) {
      .dmar_refuse_argument(
        base::c(
          "Since 'conf_level' is not specified, you need to correctly ",
          "specify 'alpha_lower' and 'alpha_upper'."
        ),
        arg = c("conf_level", "alpha_lower", "alpha_upper")
      )
    }
    # A tail of 0 puts a limit at infinity; ci_reg_coef() takes tails up to .5.
    if (alpha_lower <= 0 || alpha_upper <= 0 || alpha_lower > 0.5 ||
          alpha_upper > 0.5 || alpha_lower + alpha_upper >= 1) {
      .dmar_refuse_argument(
        base::c(
          "'alpha_lower' and 'alpha_upper' must each be above 0 (a tail ",
          "of 0 puts a limit at infinity) and at most .5, as in ci_reg_",
          "coef(), with a sum below 1."
        ),
        arg = c("alpha_lower", "alpha_upper")
      )
    }
  }
  if (!is.null(conf_level)) {
    if (!is.null(alpha_lower) || !is.null(alpha_upper)) {
      .dmar_refuse_argument(
        c(
          "'alpha_lower' and 'alpha_upper' are used only when 'conf_level' is ",
          "NULL, and 'conf_level' is ", format(conf_level), " (its default is ",
          ".95). To plan with the two tail areas, give them with ",
          "conf_level = NULL; otherwise leave both out."
        ),
        arg = c("conf_level", "alpha_lower", "alpha_upper")
      )
    }
    alpha_lower <- alpha_upper <- (1 - conf_level)/2
  }
  # The floor on a tail area (R/dmar_conditions.R), checked here for the
  # central plans as well as the noncentral ones, whose limits come from
  # ci_nc_t().
  .dmar_check_tail_floor(alpha_lower, alpha_upper,
    conf_level = conf_level,
    zero_ok = FALSE
  )
  if (!is.null(assurance)) {
    if ((assurance <= 0) || (assurance >=
                               1)) {
      .dmar_refuse_argument(
        base::c(
          "The 'assurance' must either be NULL or some value greater ",
          "than .50 and less than 1."
        ),
        arg = "assurance"
      )
    }
    if (assurance <= 0.5) {
      .dmar_refuse_argument(
        "The 'assurance' should be > .5 (but less than 1).",
        arg = "assurance"
      )
    }
  }
  if ((!is.null(true_R2_j_X_without_j) && !is.null(true_R2_Y_X)) &&
        (!is.null(true_cor_XX) && !is.null(true_cor_YX))) {
    .dmar_refuse_argument(
      base::c(
        "Since 'true_R2_j_X_without_j' and 'true_R2_Y_X' are specified, ",
        "do not specify 'true_cor_XX' or 'true_cor_YX' (or vice versa)."
      ),
      arg = c("true_R2_j_X_without_j", "true_R2_Y_X", "true_cor_XX")
    )
  }
  if (!is.null(true_cor_XX) && !is.null(true_cor_YX)) {
    if (!is.null(true_R2_j_X_without_j) || !is.null(true_R2_Y_X)) {
      .dmar_refuse_argument(
        base::c(
          "Since 'true_cor_XX' and 'true_cor_YX' are specified, do not ",
          "specify 'true_R2_Y_X' or 'true_R2_j_X_without_j'."
        ),
        arg = c("true_cor_XX", "true_cor_YX", "true_R2_Y_X")
      )
    }
    if (is.null(which_predictor) || !is.numeric(which_predictor) ||
          length(which_predictor) != 1L || which_predictor < 1 ||
          which_predictor > p || which_predictor != round(which_predictor)) {
      .dmar_refuse_argument(
        sprintf(
          base::paste0(
            "'which_predictor' must be a whole number between 1 and p = ",
            "%d: on the covariance structure path it says which ",
            "coefficient is planned for."
          ), p
        ),
        arg = "which_predictor"
      )
    }
    true_R2_Y_X <- (true_cor_YX %*% solve(true_cor_XX) %*% true_cor_YX)
    true_R2_j_X_without_j <- 1 - 1/solve(true_cor_XX)[
      which_predictor,
      which_predictor
    ]
    # Evaluate the reduced regression to verify compatible dimensions and
    # an invertible predictor matrix. It is empty with only one predictor.
    if (p > 1) {
      true_cor_YX[-which_predictor] %*%
        solve(true_cor_XX[-which_predictor, -which_predictor]) %*%
        true_cor_YX[-which_predictor]
    }
    # The correlations imply the standardized coefficient; on the scale that
    # true_sd_Y and true_sd_X describe, the coefficient is that times
    # true_sd_Y / true_sd_X (Kelley & Maxwell, 2003, p. 316), and it is on
    # that scale that a supplied true_reg_coef_j is checked.
    b_j_tmp <- (solve(true_cor_XX) %*% true_cor_YX)[which_predictor]*
      (true_sd_Y/true_sd_X)
    if (!is.null(true_reg_coef_j)) {
      if (!isTRUE(all.equal(as.numeric(true_reg_coef_j), as.numeric(
        b_j_tmp
      )))) {
        .dmar_refuse_argument(
          sprintf(
            base::paste0(
              "'true_reg_coef_j' (%s) is not the coefficient the ",
              "correlations 'true_cor_XX' and 'true_cor_YX' imply on the ",
              "scale 'true_sd_Y' and 'true_sd_X' describe (%s); give the ",
              "implied value or leave 'true_reg_coef_j' out."
            ),
            format(true_reg_coef_j, digits = 7), format(b_j_tmp, digits = 7)
          ),
          arg = "true_reg_coef_j", value = true_reg_coef_j, implied = b_j_tmp
        )
      }
    }
    true_reg_coef_j <- b_j_tmp
  }
  if (!is.null(true_R2_j_X_without_j) && !is.null(true_R2_Y_X) && (is.null(
    true_cor_XX
  ) ||
    is.null(true_cor_YX))) {
    if (is.null(true_reg_coef_j)) {
      .dmar_refuse_argument(
        base::c(
          "Since 'true_cor_XX' and 'true_cor_YX' are not specified, ",
          "implying 'true_R2_j_X_without_j' and 'true_R2_Y_X' are ",
          "specified, 'true_reg_coef_j' must also be specified."
        ),
        arg = "true_reg_coef_j"
      )
    }
  }
  # The width of the interval ci_reg_coef() reports is the sum of its two
  # quantiles times the standard error; n0, the first sample size the
  # search tries, has the normal quantiles.
  q_sum <- function(quantile, ...) {
    quantile(alpha_lower, ..., lower.tail = FALSE) +
      quantile(alpha_upper, ..., lower.tail = FALSE)
  }
  # The squared standard error of b_j at sample size n, at the expected
  # squared multiple correlations (Kelley & Maxwell, 2003, Equation 2).
  central_var <- function(n) {
    E_rho2_Y_X <- Expected_R2(true_R2 = true_R2_Y_X, N = n, p = p)
    E_rho2_j_X_without_j <- Expected_R2(
      true_R2 = true_R2_j_X_without_j, N = n, p = p - 1
    )
    ((1 - E_rho2_Y_X)/((1 - E_rho2_j_X_without_j)*(n - p - 1)))*
      ((true_sd_Y^2)/(true_sd_X^2))
  }
  # The plan without assurance: the smallest N of at least p + 2 (one
  # residual degree of freedom) at which that width is no wider than
  # `width`. The width does not increase with N (in every one of 1,866
  # planning sets checked from p + 2), so the doubling and bisection of
  # .reg_coef_first_n() (R/reg_coef_assurance_internals.R) find it.
  central_plan <- function(q) {
    n0 <- (((q(qnorm)/width)^2)*(1 - true_R2_Y_X)/
             (1 - true_R2_j_X_without_j))*((true_sd_Y^2)/(true_sd_X^2)) + p + 1
    .reg_coef_first_n(function(n) {
      q(qt, n - p - 1)*sqrt(central_var(n)) <=
        width
    }, lower = p + 2, guess = n0)
  }
  # Kelley and Maxwell (2003, Equation 3) at the plan n without assurance
  # (the width at the expected squared multiple correlations), with the
  # quantile sum q: the plan for the variance of b_j there multiplied by the
  # `assurance` quantile of a chi square on n - 1 degrees of freedom over
  # n - p - 1.
  chisq_plan <- function(q, n) {
    ceiling(((q(qt, n - p - 1)/width)^2)*central_var(n)*
              qchisq(assurance, n - 1) + p + 1)
  }
  # Older analytic paths accepted unit SDs when omitted for a standardized
  # solution. A raw-scale interval requires positive population SDs.
  if (!is.numeric(true_sd_X) || length(true_sd_X) != 1L ||
        !is.finite(true_sd_X) || true_sd_X <= 0 ||
        !is.numeric(true_sd_Y) || length(true_sd_Y) != 1L ||
        !is.finite(true_sd_Y) || true_sd_Y <= 0) {
    .dmar_refuse_argument(
      "Both population standard deviations must be positive.",
      arg = c("true_sd_X", "true_sd_Y")
    )
  }
  R2 <- as.numeric(true_R2_Y_X)
  R2_j <- as.numeric(true_R2_j_X_without_j)
  if (length(R2) != 1L || !is.finite(R2) || R2 < 0 || R2 >= 1 ||
        length(R2_j) != 1L || !is.finite(R2_j) || R2_j < 0 || R2_j >= 1) {
    .dmar_refuse_argument(c(
      "The two population squared multiple correlations must be at least ",
      "zero and below one for an estimable regression interval."
    ), arg = c("true_R2_Y_X", "true_R2_j_X_without_j"))
  }
  sd_ratio <- true_sd_Y/true_sd_X
  K <- (sd_ratio^2)*(1 - R2)/(1 - R2_j)
  plan_table <- function(n, attained = NA_real_, mc = NULL) {
    terms <- "necessary_N"
    values <- n
    if (!is.null(assurance)) {
      terms <- c(terms, "assurance", "assurance_attained")
      values <- c(values, assurance, attained)
    } else if (!is.null(mc)) {
      terms <- c(terms, "mean_ci_width")
      values <- c(values, attained)
    }
    if (!is.null(mc)) {
      terms <- c(terms, "G")
      values <- c(values, G)
    }
    out <- .as_dmar_tbl(data.frame(term = terms, value = values),
      conf_level = conf_level, subclass = "dmar_ss_aipe",
      planning_inputs = list(
        true_R2_Y_X = R2, true_R2_j_X_without_j = R2_j, p = p, width = width,
        which_width = which_width, alpha_lower = alpha_lower,
        alpha_upper = alpha_upper, assurance = assurance
      )
    )
    if (!is.null(mc)) {
      field <- if (is.null(assurance)) "mean_width_mc_se" else "assurance_mc_se"
      attr(out, field) <- mc
    }
    if (!is.null(assurance)) {
      probability <- if (method == "simulation") {
        "simulation"
      } else if (standardized) {
        "not computed"
      } else {
        "exact"
      }
      out <- .ss_aipe_assurance_record(out, method, probability)
    }
    .ss_aipe_plan_record(out, method)
  }
  if (!standardized) {
    # The half moment of F(nu, nu + 1) reduces to sqrt((nu + 1)/nu).
    guess <- ((q_sum(qnorm)/width)^2)*K + p + 1
    mean_width <- function(n) q_sum(qt, n - p - 1)*sqrt(K/(n - p - 1))
    N <- .reg_coef_first_n(function(n) mean_width(n) <= width,
      lower = p + 2, guess = guess
    )
    if (method == "analytic") {
      if (is.null(assurance)) return(plan_table(N))
      result <- .reg_coef_assurance_search(N, function(n) {
        .reg_coef_raw_width_prob(
          n, p, R2, R2_j, sd_ratio, width, alpha_lower, alpha_upper
        )
      }, assurance)
      return(plan_table(result[["n"]], result[["attained"]]))
    }
    uniforms <- stats::runif(G)
    summaries <- function(n) {
      nu <- n - p - 1
      widths <- q_sum(qt, nu)*sqrt(K*.qf_exact(uniforms, nu, nu + 1)/(nu + 1))
      .reg_coef_width_summaries(widths, width)
    }
  } else {
    N <- central_plan(q_sum)
    if (method == "simulation") {
      beta <- as.numeric(true_reg_coef_j)
      increment <- (beta^2)*(1 - R2_j)
      if (increment > R2 + 1e-8 || (p == 1 && abs(increment - R2) > 1e-8)) {
        .dmar_refuse_argument(c(
          "The squared standardized coefficient times (1 - R2_j) is the ",
          "increment in the model R-squared. It cannot exceed the total ",
          "and must equal it for one predictor."
        ), arg = c("true_reg_coef_j", "true_R2_Y_X", "true_R2_j_X_without_j"))
      }
      marginal <- if (!is.null(true_cor_YX)) as.numeric(true_cor_YX)[
        which_predictor
      ]
      ad <- .reg_coef_std_ad_values(R2, R2_j, beta, p, marginal)
      if (beta < 0) {
        beta <- -beta
        ad <- -ad
        swap <- alpha_lower
        alpha_lower <- alpha_upper
        alpha_upper <- swap
      }
      base <- .reg_coef_std_base_draws(G, p)
      interval <- if (noncentral) "noncentral" else "central"
      summaries <- function(n) {
        draws <- .reg_coef_std_draws_at(base, n, beta, R2, R2_j)
        .reg_coef_std_width_summaries(
          draws, ad, width, alpha_lower, alpha_upper, interval
        )
      }
    } else if (!noncentral) {
      if (is.null(assurance)) return(plan_table(N))
      return(plan_table(chisq_plan(q_sum, N)))
    }
  }
  if (method == "simulation") {
    result <- .reg_coef_simulated_width_plan(
      summaries, p + 2, N, width, assurance
    )
    return(plan_table(result[["n"]], result[["estimate"]], result[["se"]]))
  }
  if (noncentral) {
    # The width of the noncentral interval at sample size n, at the
    # expected squared multiple correlations, with R2_Y the population value
    # of that of Y (true_R2_Y_X, or a lower confidence limit of it below).
    nc_width <- function(n, R2_Y) {
      ci <- ci_reg_coef(
        reg_coef_j = true_reg_coef_j, se_reg_coef_j = NULL,
        sd_Y = true_sd_Y, sd_X = true_sd_X, N = n, p = p,
        R2_Y_X = Expected_R2(true_R2 = R2_Y, N = n, p = p),
        R2_j_X_without_j = Expected_R2(
          true_R2 = true_R2_j_X_without_j, N = n, p = p - 1
        ),
        conf_level = NULL, R2_Y_X_without_j = NULL, t_value = NULL,
        alpha_lower = alpha_lower, alpha_upper = alpha_upper,
        noncentral = TRUE
      )
      ci[["value"]][ci[["term"]] == "ci_upper"] - ci[["value"]][ci[[
        "term"
      ]] == "ci_lower"]
    }
    # The plan without assurance: the smallest N of at least p + 2 at which
    # that width is no wider than `width`, found from the central plan N,
    # which is near it. The width does not increase with N (in every one of
    # 492 planning sets checked), and at N = p + 2, one degree of freedom,
    # ci_nc_t() gives its limits without complaint.
    N_NC <- .reg_coef_first_n(function(n) nc_width(n, true_R2_Y_X) <= width,
      lower = p + 2, guess = N
    )
    if (noncentral == TRUE && is.null(assurance)) {
      return(plan_table(N_NC))
    }
    # The approximation of method = "analytic" for the noncentral
    # plan (Kelley, 2007a, 2007b, and MBESS): the plan without assurance again,
    # not below N_NC, with a lower confidence limit (at level `assurance`)
    # of the squared multiple correlation in place of its population value.
    nc_assurance_approx <- function() {
      R2_lower <- ci_R2(
        R2 = Expected_R2(true_R2 = true_R2_Y_X, N = N_NC, p = p), df_1 = p,
        df_2 = N_NC - p - 1, conf_level = assurance, F_value = NULL,
        N = NULL, p = NULL, alpha_lower = NULL, alpha_upper = NULL
      )[1, 2]
      .reg_coef_first_n(function(n) nc_width(n, R2_lower) <= width,
        lower = N_NC
      )
    }
    plan_table(nc_assurance_approx())
  }
}
