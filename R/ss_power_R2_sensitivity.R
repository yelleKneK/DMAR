#' Sensitivity Analysis for Sample Size Planning to Make the Omnibus Test of
#' \eqn{R^2} Sufficiently Powerful
#'
#' @description
#' Monte Carlo sensitivity analysis for the power of the omnibus
#' \emph{F}-test of the squared multiple correlation coefficient (\eqn{R^2}).
#' Given a \code{supposed_R2} used for sample size planning and a
#' \code{true_R2} that actually obtains in the population (the two need not
#' agree), the function draws \code{G} replications, fits the regression,
#' compares \eqn{F} to its critical value, and reports the realized empirical
#' power and a summary of the realized \eqn{R^2} and \eqn{F} distributions.
#' The simulation honors the same \code{random_predictors} /
#' \code{generate_random_predictors} crossing as
#' \code{\link{ss_aipe_R2_sensitivity}}, so the user can examine the effect
#' of planning under one regression model (fixed or random predictors) but
#' actually realizing the other.
#'
#' @param true_R2 Value of the population squared multiple correlation
#'   coefficient
#' @param supposed_R2 Value of the squared multiple correlation coefficient used
#'   for sample size planning. Either \code{supposed_R2} or \code{specified_N}
#'   must be supplied (not both).
#' @param desired_power Desired degree of statistical power used for planning
#' @param p Number of predictors
#' @param alpha_level Type I error rate
#' @param random_predictors Whether the sample size planning step treats
#'   predictors as random (\code{TRUE}, the default) or fixed (\code{FALSE})
#' @param specified_N Sample size at which the realized power should be
#'   computed; alternative to specifying \code{supposed_R2}
#' @param generate_random_predictors Whether the internal simulation should
#'   generate predictors as random (\code{TRUE}, the default) or fixed
#'   (\code{FALSE})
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
#' @param G The number of data sets generated for the run.
#' @param progress Whether to print the iteration number during the simulation
#' @param filename Optional path of a CSV file to receive the per-replication
#'   results (the observed \eqn{R^2} \code{R2} and \eqn{F} statistic
#'   \code{F_value}), overwriting any
#'   file already at that path; the default \code{NULL} writes nothing, and a
#'   throwaway run that wants the file should point it at
#'   \code{tempfile(fileext = ".csv")}.
#' @inheritParams simulate_ancova_data seed
#'
#' @details
#' When \code{supposed_R2} equals \code{true_R2}, the function performs a
#' straight Monte Carlo evaluation of the planning procedure (no
#' misspecification). Pass \code{specified_N} to evaluate realized power at
#' a specified sample size; in that case \code{supposed_R2} must not be
#' supplied. The crossing of \code{random_predictors} (used in planning)
#' with \code{generate_random_predictors} (used in the simulation) lets
#' the user inspect the consequences of planning under one regression
#' model but realizing the other. With \code{random_predictors = TRUE}
#' the plan uses the exact distribution of the sample \eqn{R^2} (Gurland,
#' 1968), as \code{\link{ss_power_R2}} does. See Gatsonis and Sampson
#' (1989) for the comparison of fixed and random predictor power for the
#' omnibus test.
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
#' replications. The \code{term} entries are: \code{total_N} (the
#' sample size evaluated), \code{empirical_power} (the proportion of
#' replications on which \eqn{F} exceeded the critical value),
#' \code{analytic_power} (computed from \code{\link{ss_power_R2}} under
#' the same model as planning), \code{mean_R2} / \code{median_R2} /
#' \code{sd_R2} and \code{mean_F_value} / \code{median_F_value} /
#' \code{sd_F_value}
#' (summaries of the realized \eqn{R^2} and \eqn{F}), \code{F_crit}
#' (the critical value), and the input echoes \code{p},
#' \code{true_R2}, \code{supposed_R2} and \code{desired_power} (both
#' NA when \code{specified_N} was supplied instead), and
#' \code{alpha_level}. The result carries the
#' \code{dmar_ss_power_sensitivity} class, so \code{\link[generics]{tidy}}
#' reports the planned sample size beside the empirical and analytic power,
#' and \code{\link[generics]{glance}} adds the simulated \eqn{R^2} and
#' \eqn{F} distribution beside the echoed inputs.
#'
#' @template fitted_table_value
#' @references
#' Cohen, J. (1988). \emph{Statistical power analysis for the behavioral
#'   sciences} (2nd ed.). Hillsdale, NJ: Lawrence Erlbaum.
#'
#' Gatsonis, C., & Sampson, A. R. (1989). Multiple correlation: Exact
#'   power and sample size calculations. \emph{Psychological Bulletin,
#'   106}(3), 516--524.
#'
#' Gurland, J. (1968). A relatively simple form of the distribution of the
#'   multiple correlation coefficient. \emph{Journal of the Royal
#'   Statistical Society, Series B, 30}(2), 276--283.
#'   \doi{10.1111/j.2517-6161.1968.tb00726.x}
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
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso
#' \code{\link{ss_power_R2}}, \code{\link{ss_aipe_R2_sensitivity}},
#' \code{\link{ci_R2}}
#'
#' @examples
#' set.seed(113)
#' # Realized power when planning under the fixed-predictor model but the
#' # data are actually generated with random predictors. G = 200 keeps the
#' # example quick; a reported analysis deserves the default G of 10000.
#' ss_power_R2_sensitivity(
#'   true_R2 = 0.30, supposed_R2 = 0.30,
#'   desired_power = 0.80, p = 5,
#'   random_predictors = FALSE,
#'   generate_random_predictors = TRUE,
#'   G = 200, progress = FALSE
#' )
#'
#' @keywords design
#'
#' @seealso \code{\link{design_consequences}} for what a chosen design delivers:
#'   power, the Type S (sign) and Type M (exaggeration) errors of the
#'   significance filter, and the expected confidence interval width.
#'
#' @family sample size for power
#'
#' @inheritSection ss_aipe_cv_sensitivity The record of the simulation
#' @export
#' @importFrom MASS mvrnorm
#' @importFrom utils write.csv

ss_power_R2_sensitivity <- function(true_R2 = NULL, supposed_R2 = NULL,
                                    desired_power = 0.85, p = NULL,
                                    alpha_level = 0.05,
                                    random_predictors = TRUE,
                                    specified_N = NULL,
                                    generate_random_predictors = TRUE,
                                    true_cor_YX = 0.3, true_cor_XX = 0.3,
                                    G = 10000L,
                                    progress = TRUE, filename = NULL,
                                    seed = NULL) {
  .dmar_check_flag(progress, "progress")
  .dmar_check_alpha_level(alpha_level)
  .dmar_check_numbers("ss_power_R2_sensitivity", c(
    "true_R2", "true_cor_YX",
    "true_cor_XX"
  ))
  if (is.null(true_R2)) {
    .dmar_refuse_argument(
      "You must specify \'true_R2\'.",
      arg = "true_R2"
    )
  }
  if (true_R2 >= 1 || true_R2 <= 0) {
    .dmar_refuse_argument(
      "\'true_R2\' must be between zero and one.",
      arg = "true_R2"
    )
  }
  if (is.null(p)) {
    .dmar_refuse_argument(
      "You must specify \'p\' (the number of predictors).",
      arg = "p"
    )
  }
  p <- .dmar_check_count(p, "p")
  .check_R2_sim_covariance(p, true_cor_YX, true_cor_XX)
  if (alpha_level <= 0 || alpha_level >= 1) {
    .dmar_refuse_argument(
      "\'alpha_level\' must be in (0, 1).",
      arg = "alpha_level"
    )
  }
  if (is.null(specified_N) || !is.null(desired_power)) {
    .dmar_check_desired_power(desired_power)
  }
  G <- .dmar_check_count(G, "G")
  .dmar_local_seed(seed)

  if (is.null(supposed_R2) && is.null(specified_N)) {
    .dmar_refuse_argument(
      "You must specify either \'supposed_R2\' or \'specified_N\'.",
      arg = c("supposed_R2", "specified_N")
    )
  }
  if (!is.null(supposed_R2) && !is.null(specified_N)) {
    .dmar_refuse_argument(
      "You must specify either \'supposed_R2\' or \'specified_N\', not both.",
      arg = c("supposed_R2", "specified_N")
    )
  }
  .check_filename(filename)

  # No warning is muffled in this function: the planner and the
  # per-replication least squares fits are silent in ordinary use, and a
  # warning that does surface is information the user should see.
  if (!is.null(supposed_R2)) {
    if (supposed_R2 >= 1 || supposed_R2 <= 0) {
      .dmar_refuse_argument(
        "\'supposed_R2\' must be between zero and one.",
        arg = "supposed_R2"
      )
    }
    N <- ss_power_R2(
      true_R2 = supposed_R2,
      alpha_level = alpha_level,
      desired_power = desired_power,
      p = p,
      random_predictors = random_predictors
    )[["value"]][1]
  } else {
    # A fractional N, or one leaving no residual degrees of freedom, would give
    # a degenerate simulated fit (NaN power, saturated R^2); reject it.
    N <- .check_whole_n(specified_N, "specified_N", p + 2L)
  }

  # Build the joint Y, X covariance so that the population R^2 is exactly
  # true_R2, with unit predictor variances and equal covariances with the
  # outcome.
  MU <- rep(0, p + 1)
  sigma_YX <- rbind(rep(true_cor_YX, p))
  sigma_XY <- t(sigma_YX)
  Sigma_XX <- matrix(rep(true_cor_XX, p^2), nrow = p, ncol = p)
  diag(Sigma_XX) <- 1
  Numerator_P_Square <- sigma_YX %*% solve(Sigma_XX) %*% sigma_XY
  sigma_Y <- Numerator_P_Square/true_R2
  Sigma <- rbind(c(sigma_Y, sigma_YX), cbind(sigma_XY, Sigma_XX))

  f_crit <- .qf_exact(alpha_level, df1 = p, df2 = N - p - 1, lower_tail = FALSE)

  Results <- matrix(NA_real_, G, 2)
  colnames(Results) <- c("R2", "F_value")

  if (generate_random_predictors) {
    for (i in seq_len(G)) {
      if (progress) message(i)
      # The model formula reads DATA from this frame.
      # nolint start: object_usage_linter.
      DATA <- MASS::mvrnorm(N, mu = MU, Sigma = Sigma)
      # nolint end
      fit <- lm(DATA[, 1] ~ DATA[, -1, drop = FALSE])
      sm <- summary(fit)
      Results[i, 1] <- sm[["r.squared"]]
      Results[i, 2] <- sm[["fstatistic"]][1]
    }
  } else {
    DATA_Pop <- .fixed_R2_predictors(N, MU, Sigma)
    BETA <- cbind(c(sigma_YX %*% solve(Sigma_XX)))
    True_Y <- DATA_Pop %*% BETA
    for (i in seq_len(G)) {
      if (progress) message(i)
      # The model formula reads Obs_Y from this frame.
      # nolint start: object_usage_linter.
      Obs_Y <- True_Y + rnorm(N, 0, sqrt(sigma_Y*(1 - true_R2)))
      # nolint end
      fit <- lm(Obs_Y ~ DATA_Pop)
      sm <- summary(fit)
      Results[i, 1] <- sm[["r.squared"]]
      Results[i, 2] <- sm[["fstatistic"]][1]
    }
  }

  Results_df <- as.data.frame(Results)
  if (!is.null(filename)) {
    message(
      "Writing the per-replication results to '", filename,
      "' (any file already there is overwritten)."
    )
    utils::write.csv(Results_df, filename, row.names = FALSE)
  }

  empirical_power <- mean(Results_df[["F_value"]] >= f_crit, na.rm = TRUE)
  analytic_power <- ss_power_R2(
    true_R2 = true_R2, p = p,
    alpha_level = alpha_level,
    specified_N = N,
    random_predictors = random_predictors
  )[["value"]][2]

  Summary <- data.frame(
    term = c(
      "total_N", "empirical_power", "analytic_power",
      "mean_R2", "median_R2", "sd_R2",
      "mean_F_value", "median_F_value", "sd_F_value", "F_crit",
      "p", "true_R2", "supposed_R2",
      "desired_power", "alpha_level"
    ),
    value = c(
      N, empirical_power, analytic_power,
      mean(Results_df[["R2"]], na.rm = TRUE),
      median(Results_df[["R2"]], na.rm = TRUE),
      sqrt(var(Results_df[["R2"]], na.rm = TRUE)),
      mean(Results_df[["F_value"]], na.rm = TRUE),
      median(Results_df[["F_value"]], na.rm = TRUE),
      sqrt(var(Results_df[["F_value"]], na.rm = TRUE)),
      f_crit,
      p, true_R2,
      if (is.null(supposed_R2)) NA_real_ else supposed_R2,
      if (is.null(supposed_R2)) NA_real_ else desired_power,
      alpha_level
    )
  )

  class(Summary) <- c("dmar_ss_power_sensitivity", class(Summary))
  .ss_sens_record(
    .as_dmar_tbl(Summary), G,
    !is.na(Results_df[["F_value"]])
  )
}
