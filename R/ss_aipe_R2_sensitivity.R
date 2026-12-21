#' Sensitivity Analysis for Sample Size Planning With the Goal of Accuracy in
#' Parameter Estimation (I.e., a Narrow Observed Confidence Interval)
#'
#' @description
#' Simulate studies at the population squared multiple correlation
#' \code{true_R2} to assess interval width and coverage at a specified sample
#' size or at a sample size planned from \code{supposed_R2}.
#'
#' @param true_R2 Value of the population squared multiple correlation
#'   coefficient
#' @param supposed_R2 Population squared multiple correlation used to plan the
#'   sample size before simulating studies at \code{true_R2}.
#' @param method Computation used to select a size from \code{supposed_R2}.
#'   Use \code{"simulation"} (default) or \code{"analytic"}.
#' @param width Full confidence interval width of interest
#' @param p Number of predictors
#' @param random_predictors Use random-predictor (\code{TRUE}) or
#'   fixed-predictor (\code{FALSE}) theory for sample size planning and the
#'   confidence interval computed in each replication.
#' @param specified_N Selected sample size to use in order to determine
#'   distributional properties at a given value of sample size. Give
#'   \code{supposed_R2} or \code{specified_N}, not both; a call that gives both
#'   is refused with a condition of class \code{dmar_argument_invalid}.
#' @param assurance Parameter to ensure confidence interval width with a
#'   specified degree of certainty
#' @inheritParams ss_aipe_icc conf_level
#' @param generate_random_predictors Specify whether the simulation should be
#'   based on random (default) or fixed regressors.
#' @param true_cor_YX Finite nonzero starting covariance of the outcome
#'   with each predictor. The outcome variance is scaled to attain
#'   \code{true_R2}. With \eqn{c} equal to this starting covariance and
#'   \eqn{r} equal to \code{true_cor_XX}, the resulting correlation of
#'   the outcome with each predictor is
#'   \eqn{\mathrm{sign}(c)\sqrt{\rho^2[1+(p-1)r]/p}}, where
#'   \eqn{\rho^2} is \code{true_R2}.
#' @param true_cor_XX Common correlation between distinct predictors. For
#'   \eqn{p>1} it lies strictly between \eqn{-1/(p-1)} and 1. A single
#'   predictor has no off-diagonal correlations.
#' @param G Number of data sets in the sensitivity run and, when planning
#'   by simulation, per size in the final search (up to 500 in the initial
#'   search).
#' @param progress Should the iteration number (between 1 and \code{G}) during
#'   the run of the function
#' @param filename Optional path of a CSV file to receive the per-replication
#'   results (the confidence limits \code{ci_lower} and \code{ci_upper}, the
#'   observed \eqn{R^2} \code{R2}, the one-sided widths \code{ci_width_lower}
#'   and \code{ci_width_upper}, measured from the observed \eqn{R^2} to each
#'   limit, and the full width \code{ci_width}, the quantities the
#'   \code{*_ci_width_lower}, \code{*_ci_width_upper}, and \code{*_ci_width}
#'   rows summarize), overwriting any file already at
#'   that path; the default \code{NULL} writes nothing, and a throwaway run
#'   that wants the file should point it at \code{tempfile(fileext = ".csv")}.
#' @param seed \code{NULL} (the default) to draw from the current random
#'   number stream, or a single number that makes the run reproducible; a
#'   supplied seed is set for this call only, and the caller's random
#'   number state is restored when the function returns.
#'
#' @details
#' With \code{supposed_R2}, \code{\link{ss_aipe_R2}} first chooses a size.
#' The sensitivity run then uses fresh draws. Give \code{specified_N}
#' to evaluate a sample size directly.
#'
#' For measured predictors that vary across samples, as in many social
#' science studies, the defaults draw new predictor and response values in
#' each replication from a multivariate normal population and compute a
#' random-predictor interval. For a fixed design, set both
#' \code{random_predictors = FALSE} and
#' \code{generate_random_predictors = FALSE}
#' to hold the predictor matrix fixed, simulate new responses, and compute
#' a fixed-predictor interval. The two switches can also be varied separately
#' to study how an interval performs under a different sampling design.
#'
#' When \code{generate_random_predictors = FALSE}, the centered predictor
#' cross-product divided by \eqn{N} equals the specified predictor
#' covariance. The fixed design then has noncentrality
#' \eqn{N \rho^2/(1 - \rho^2)} at the supplied population squared
#' multiple correlation.
#'
#' @return
#' A \code{data.frame} with columns \code{term} and \code{value}
#' summarizing the Monte Carlo sensitivity analysis across \code{G}
#' replications. The \code{term} entries are: \code{mean_ci_lower},
#' \code{median_ci_lower}, \code{sd_ci_lower},
#' \code{mean_ci_upper}, \code{median_ci_upper},
#' \code{sd_ci_upper} (summaries of the realized confidence limits);
#' \code{mean_R2}, \code{median_R2}, \code{sd_R2} (summaries of the
#' observed \eqn{R^2}); \code{mean_ci_width_lower},
#' \code{median_ci_width_lower}, \code{sd_ci_width_lower},
#' \code{mean_ci_width_upper}, \code{median_ci_width_upper},
#' \code{sd_ci_width_upper} (summaries of the one-sided widths, measured
#' from the observed \eqn{R^2} to each limit); \code{mean_ci_width},
#' \code{median_ci_width}, \code{sd_ci_width} (summaries of the full
#' interval widths); \code{pct_ci_less_width} (proportion of intervals with
#' width at or below the planning target \code{width});
#' \code{pct_ci_miss_low} and \code{pct_ci_miss_high} (tail-specific
#' empirical non-coverage of \code{true_R2});
#' \code{total_type_I_error} (overall empirical non-coverage, the sum of
#' the two tails); and the input
#' echoes \code{total_N} (the sample size evaluated), \code{p},
#' \code{true_R2}, \code{supposed_R2} (NA when \code{specified_N} was
#' supplied instead), \code{width}, \code{conf_level}, and
#' \code{assurance} (present only when an assurance was supplied). The
#' proportion rows are on the 0 to 1 scale, not percentages. The number
#' of replications on which a confidence interval could not be obtained
#' is \code{attr(x, "simulation")$failed} (see the section on the record
#' of the simulation).
#'
#' The limit, width and noncoverage summaries use only replications
#' with both confidence limits. An interval that ends at the population
#' value covers it. If no replication returns both limits, these summaries
#' are missing. The summaries of observed \eqn{R^2} use all finite point
#' estimates. The \code{simulation} attribute records all attempted and
#' failed replications, so the unconditional failure proportion is
#' \code{failed / attempted}.
#'
#' @template fitted_table_value
#' @references
#' Algina, J. & Olejnik, S. (2000). Determining sample size for accurate
#' estimation of the squared
#' multiple correlation coefficient. \emph{Multivariate Behavioral Research,
#' 35}, 119--137.
#'   \doi{10.1207/s15327906mbr3501_5}
#'
#' Gatsonis, C. & Sampson, A. R. (1989). Multiple Correlation: Exact power and
#' sample size calculations.
#' \emph{Psychological Bulletin, 106}(3), 516--524.
#'
#' Kelley, K. (2008). Sample size planning for the squared multiple correlation
#' coefficient:
#' Accuracy in parameter estimation via narrow confidence intervals,
#' \emph{Multivariate Behavioral
#' Research, 43}(4), 524--555. \doi{10.1080/00273170802490632}
#'
#' Kelley, K., & Maxwell, S. E. (2008). Sample size planning with
#'   applications to multiple regression: Power and accuracy for omnibus
#'   and targeted effects. In P. Alasuutari, L. Bickman, & J. Brannen
#'   (Eds.), \emph{The Sage handbook of social research methods}
#'   (pp. 166--192). Sage.
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge. (See Chapter 3 on \eqn{R^2} as a model comparison
#'   effect size.)
#'
#' Steiger, J. H., & Fouladi, R. T. (1992). R2: A computer program for
#'   interval estimation, power calculations, sample size estimation, and
#'   hypothesis testing in multiple regression. \emph{Behavior Research
#'   Methods, Instruments, & Computers, 24}(4), 581--582.
#'   \doi{10.3758/BF03203611}
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso
#' \code{\link{ci_R2}}, \code{\link{ci_nc_t}}, \code{\link{ss_aipe_R2}}
#'
#' @examples
#' # The planner used .4 for a population squared multiple correlation
#' # coefficient that is really .5. G = 25 keeps the example quick; a
#' # reported sensitivity analysis deserves the default G of 10000.
#' ss_aipe_R2_sensitivity(
#'   true_R2 = 0.5, supposed_R2 = 0.4, width = 0.10, p = 5,
#'   method = "analytic", conf_level = 0.95, G = 25, progress = FALSE,
#'   seed = 113
#' )
#'
#' @keywords design
#'
#' @seealso \code{\link{design_consequences}} for what a chosen design delivers:
#'   power, the Type S (sign) and Type M (exaggeration) errors of the
#'   significance filter, and the expected confidence interval width.
#'
#' @inheritSection ss_aipe_cv_sensitivity The record of the simulation
#' @export
#' @importFrom MASS mvrnorm
#' @importFrom utils write.csv


ss_aipe_R2_sensitivity <- function(
  true_R2 = NULL, supposed_R2 = NULL,
  width = NULL, p = NULL,
  random_predictors = TRUE, specified_N = NULL,
  assurance = NULL, conf_level = 0.95,
  generate_random_predictors = TRUE,
  true_cor_YX = 0.3, true_cor_XX = 0.3,
  G = 10000L, progress = TRUE,
  filename = NULL, seed = NULL, method = "simulation"
) {
  .dmar_check_flag(progress, "progress")
  .dmar_check_conf_level(conf_level)
  if (!is.null(width)) .dmar_check_width(width)
  .dmar_check_assurance(assurance)
  .dmar_check_numbers("ss_aipe_R2_sensitivity", c(
    "true_R2", "supposed_R2", "p",
    "true_cor_YX", "true_cor_XX"
  ))
  # Each of these three is needed with supposed_R2 and with specified_N
  # alike, so a call that leaves one out is refused here in its name.
  if (is.null(true_R2)) {
    .dmar_refuse_argument(
      base::c(
        "You need to specify 'true_R2', the population squared multiple ",
        "correlation coefficient the data are generated from."
      ),
      arg = "true_R2"
    )
  }
  if (is.null(width)) {
    .dmar_refuse_argument(
      base::c(
        "You need to specify 'width', the desired full width of the ",
        "confidence interval."
      ),
      arg = "width"
    )
  }
  if (is.null(p)) {
    .dmar_refuse_argument(
      "You need to specify 'p', the number of predictors.",
      arg = "p"
    )
  }
  # The plan is for a model with a whole number of predictors, at least
  # one.
  if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p < 1 ||
        p != round(p)) {
    .dmar_refuse_argument(c(
      "'p', the number of predictors, must be a single whole number of at ",
      "least 1; ", .dmar_given(p), "."
    ), arg = "p", value = p)
  }
  .check_R2_sim_covariance(p, true_cor_YX, true_cor_XX)
  if (true_R2 >= 1 || true_R2 <= 0) {
    .dmar_refuse_argument(
      base::c(
        "The values of \'true_R2\' (i.e., the squared multiple ",
        "correlation coefficient (R^2)) must be between zero and one."
      ),
      arg = "true_R2"
    )
  }
  # .dmar_check_width() above has refused a width that is not positive.
  if (width >= 1) {
    .dmar_refuse_argument(
      c(
        "'width' must be below 1, since an interval for a squared multiple ",
        "correlation lies in [0, 1]; ", format(width), " was given."
      ),
      arg = "width", value = width
    )
  }
  .check_filename(filename)
  G <- .dmar_check_count(G, "G")

  if (is.null(supposed_R2) && is.null(specified_N)) {
    .dmar_refuse_argument(
      "You must specify either \'supposed_R2\' or \'specified_N\'.",
      arg = c("supposed_R2", "specified_N")
    )
  }
  # Both given: the sample size planned from 'supposed_R2' would replace
  # 'specified_N' without notice, so the pair is refused, as the coefficient
  # of variation, Cliff's delta, and reliability siblings refuse it.
  if (!is.null(supposed_R2) && !is.null(specified_N)) {
    .dmar_refuse_argument(
      c(
        "You must specify 'supposed_R2' or 'specified_N', but not both. ",
        "With 'supposed_R2' the sample size is planned from it and the ",
        "simulation is run at that size; with 'specified_N' the simulation ",
        "is run at the size given. Leave out the one that does not apply."
      ),
      arg = c("supposed_R2", "specified_N")
    )
  }

  if (!is.null(assurance)) {
    if (assurance < 0 || assurance > 1) {
      .dmar_refuse_argument(
        "You must specify either \'assurance\' to be a value between 0 and 1.",
        arg = "assurance"
      )
    }
  }

  .dmar_local_seed(seed)
  if (!is.null(specified_N) && !missing(method)) {
    .dmar_refuse_argument(
      "Supply 'method' only when planning a size from 'supposed_R2'.",
      arg = "method"
    )
  }
  if (!is.null(supposed_R2)) {
    method <- .ss_aipe_method(method, "ss_aipe_R2_sensitivity")
    if (supposed_R2 >= 1 || supposed_R2 <= 0) {
      .dmar_refuse_argument(
        base::c(
          "The values of \'supposed_R2\' (i.e., the squared multiple ",
          "correlation coefficient (R^2)) must be between zero and one."
        ),
        arg = "supposed_R2"
      )
    }
    # A legacy notice about clamps at intermediate sample sizes describes the
    # search path. Warnings about the returned sample size reach the caller.
    args <- list(
      true_R2 = supposed_R2, conf_level = conf_level, width = width, p = p,
      assurance = assurance, random_predictors = random_predictors,
      method = method
    )
    if (method == "simulation") {
      args[["G_initial"]] <- min(500L, G)
      args[["G"]] <- G
    }
    N <- withCallingHandlers(
      do.call(ss_aipe_R2, args)[["value"]][1L],
      warning = function(cnd) {
        if (grepl("lower-limit clamp in ci_nc_F() fired", conditionMessage(cnd),
          fixed = TRUE
        )) {
          invokeRestart("muffleWarning")
        }
      }
    )
  } else {
    N <- specified_N
  }
  ##############################################################################

  # Means (arbitrary)
  MU <- rep(0, p + 1)

  # The outcome starts with the same covariance with each predictor.
  sigma_YX <- rbind(rep(true_cor_YX, p))
  sigma_XY <- t(sigma_YX)

  # Correlation among the predictors (arbitrary for plausible scenarios).
  Sigma_XX <- matrix(rep(true_cor_XX, p^2), nrow = p, ncol = p)
  diag(Sigma_XX) <- 1

  # Defines the numerator so that the desired P^2 (Rho Squared; Population
  # multiple correlation coefficient) can be obtained.
  Numerator_P_Square <- (sigma_YX %*% solve(Sigma_XX) %*% sigma_XY)

  # Define the variance of Y so that the pop. mult. cor. coef. is as specified.
  sigma_Y <- Numerator_P_Square/true_R2

  Sigma <- rbind(c(sigma_Y, sigma_YX), cbind(sigma_XY, Sigma_XX))
  ##############################################################################


  # ci_R2() inverts the noncentral F distribution when random_predictors is
  # FALSE, and on a replication whose observed R^2 is small enough that the
  # F statistic falls below the central critical value, ci_nc_F() clamps the
  # lower limit at zero and says so (condition class dmar_nc_F_clamp); on a
  # still smaller F it also reports that the upper limit is undefined and
  # returns NA for it. With random predictors ci_R2() reports an undefined
  # upper limit the same way, with NA and a warning, when the observed R^2
  # is at or below the alpha_upper quantile of its distribution at
  # rho^2 = 0. These are the ordinary consequence of a small observed
  # R^2 on a single replication rather than a fault in the sensitivity
  # analysis: the clamped interval enters the width and coverage rows like
  # any other, and the NA interval is counted in the simulation record. These
  # warnings are muffled on the per-replication call only; every other
  # warning reaches the user.
  ci_R2_replication <- function(R2_obs) {
    withCallingHandlers(
      try(ci_R2(
        R2 = R2_obs, conf_level = conf_level, N = N, p = p,
        random_predictors = random_predictors
      )),
      warning = function(cnd) {
        if (
          inherits(cnd, "dmar_nc_F_clamp") ||
            grepl(
              "upper noncentrality limit is undefined", conditionMessage(cnd),
              fixed = TRUE
            ) ||
            grepl(
              "the upper limit is undefined and reported as NA",
              conditionMessage(cnd), fixed = TRUE
            )
        ) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }

  R_Square_Results <- matrix(NA, G, 3)
  colnames(R_Square_Results) <- c("ci_lower", "observed_r2", "ci_upper")

  if (generate_random_predictors == TRUE) {
    for (i in seq_len(G)) {
      if (progress == TRUE) message(i)
      # The model formula reads DATA from this frame.
      # nolint start: object_usage_linter.
      DATA <- MASS::mvrnorm(N, mu = MU, Sigma = Sigma)
      # nolint end

      Regression_Results <- lm(DATA[, 1] ~ DATA[, -1])
      Summary_Regression_Results <- summary(Regression_Results)

      R_Square_Results[i, 2] <- Summary_Regression_Results[["r.squared"]]

      CI_Limits_R2 <- ci_R2_replication(R_Square_Results[i, 2])

      R_Square_Results[i, 1] <- CI_Limits_R2[1, 2]
      R_Square_Results[i, 3] <- CI_Limits_R2[3, 2]
    }
  }

  if (generate_random_predictors == FALSE) {
    DATA_Pop_Cov_Structure <- .fixed_R2_predictors(N, MU, Sigma)
    BETA <- cbind(c(sigma_YX %*% solve(Sigma_XX)))
    True_Y <- DATA_Pop_Cov_Structure %*% BETA

    for (i in seq_len(G)) {
      if (progress == TRUE) message(i)

      # So, only Y is random from sample to sample.
      # The model formula reads Obs_Y from this frame.
      # nolint start: object_usage_linter.
      Obs_Y <- True_Y + rnorm(N, 0, sqrt(sigma_Y*(1 - true_R2)))
      # nolint end

      Regression_Results <- lm(Obs_Y ~ DATA_Pop_Cov_Structure)

      Summary_Regression_Results <- summary(Regression_Results)

      R_Square_Results[i, 2] <- Summary_Regression_Results[["r.squared"]]
      CI_Limits_R2 <- ci_R2_replication(R_Square_Results[i, 2])

      R_Square_Results[i, 1] <- CI_Limits_R2[1, 2]
      R_Square_Results[i, 3] <- CI_Limits_R2[3, 2]
    }
  }


  Lower_Width_CI <- R_Square_Results[, 2] - R_Square_Results[, 1]
  Upper_Width_CI <- R_Square_Results[, 3] - R_Square_Results[, 2]
  Width_CI <- Lower_Width_CI + Upper_Width_CI
  #############################################################

  Results <- data.frame(
    ci_lower = R_Square_Results[, 1], R2 = R_Square_Results[, 2],
    ci_upper = R_Square_Results[, 3],
    ci_width_lower = Lower_Width_CI, ci_width_upper = Upper_Width_CI,
    ci_width = Width_CI
  )

  if (!is.null(filename)) {
    message(
      "Writing the per-replication results to '", filename,
      "' (any file already there is overwritten)."
    )
    utils::write.csv(Results, filename, row.names = FALSE)
  }

  has_interval <- is.finite(Results[["ci_lower"]]) &
    is.finite(Results[["ci_upper"]])
  intervals <- Results[has_interval, , drop = FALSE]
  summarize <- function(x) {
    if (!length(x)) {
      return(rep(NA_real_, 3L))
    }
    c(mean(x), stats::median(x), stats::sd(x))
  }
  proportions <- rep(NA_real_, 4L)
  if (nrow(intervals)) {
    missed_low <- true_R2 < intervals[["ci_lower"]]
    missed_high <- true_R2 > intervals[["ci_upper"]]
    proportions <- c(
      mean(intervals[["ci_width"]] <= width),
      mean(missed_low), mean(missed_high), mean(missed_low | missed_high)
    )
  }

  Summary <- data.frame(
    term = c(
      "mean_ci_lower", "median_ci_lower", "sd_ci_lower", "mean_ci_upper",
      "median_ci_upper",
      "sd_ci_upper", "mean_R2", "median_R2", "sd_R2", "mean_ci_width_lower",
      "median_ci_width_lower",
      "sd_ci_width_lower", "mean_ci_width_upper", "median_ci_width_upper",
      "sd_ci_width_upper",
      "mean_ci_width", "median_ci_width", "sd_ci_width", "pct_ci_less_width",
      "pct_ci_miss_low", "pct_ci_miss_high", "total_type_I_error",
      "total_N", "p", "true_R2", "supposed_R2", "width", "conf_level",
      if (!is.null(assurance)) "assurance"
    ),
    value = c(
      summarize(intervals[["ci_lower"]]), summarize(intervals[["ci_upper"]]),
      summarize(Results[["R2"]][is.finite(Results[["R2"]])]),
      summarize(intervals[["ci_width_lower"]]),
      summarize(intervals[["ci_width_upper"]]),
      summarize(intervals[["ci_width"]]), proportions,
      N, p, true_R2,
      if (is.null(supposed_R2)) NA_real_ else supposed_R2,
      width, conf_level,
      if (!is.null(assurance)) assurance
    )
  )

  out <- .ss_sens_record(
    .as_dmar_tbl(Summary, conf_level = conf_level), G,
    has_interval, conf_level
  )
  if (is.null(specified_N)) out <- .ss_aipe_plan_record(out, method)
  out
}
