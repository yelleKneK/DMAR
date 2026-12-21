#' Sensitivity of a Latent R-Squared Plan to Its Population Assumptions
#'
#' At a fixed sample size, simulate studies under the planning population
#' and each alternative population. Fit the original analysis model to every
#' study. Compare the chance of detecting a latent regression with the
#' accuracy of its profile-likelihood interval.
#'
#' @param fit A fitted single-group continuous Gaussian maximum-likelihood
#'   `lavaan` SEM supported by [ci_sem_R2()], or a result from
#'   [ss_power_sem_R2()] or [ss_aipe_sem_R2()]. With a plan, its selected
#'   sample size, outcome, test level, confidence level and target width
#'   supply the defaults.
#' @param scenarios Named list of fitted `lavaan` population models, or a
#'   single alternative fit. Each fit must meet the eligibility requirements
#'   of [ci_sem_R2()], including freely estimated target slopes. To represent
#'   a population with zero slopes, fit that syntax to population moments
#'   with zero association. Use the same observed variables, latent outcome
#'   and direct latent predictors. Ensure the latent variables represent
#'   comparable constructs in each population. The model-implied moments of
#'   each fit generate new samples, and its population latent R-squared is
#'   the coverage target. For example, vary indicator loadings or regression
#'   slopes. The first row, named `planning`, always uses the original fit
#'   for both generation and analysis.
#' @param specified_N Total sample size per simulated study. Required for a
#'   fitted SEM or a plan with no qualifying candidate sample size.
#' @param outcome Name of the endogenous latent factor. May be omitted when
#'   there is one eligible outcome or the supplied plan selects it.
#' @param width Optional target full confidence interval width on the
#'   R-squared scale. Pass the original width to evaluate the implications of
#'   misspecification for accuracy in parameter estimation (AIPE).
#' @param conf_level Confidence level for the profile interval. Defaults to
#'   the plan's level, or .95.
#' @param alpha_level Significance level for the likelihood-ratio test of all
#'   direct latent slopes equal to zero. Defaults to the plan's level, or .05.
#' @param G Number of attempted studies per population. Profile refitting
#'   can be computationally intensive. Use Monte Carlo uncertainty to judge
#'   the adequacy of the simulation size.
#' @param seed Optional integer seed. When supplied, the caller's random
#'   number state is restored on return.
#' @return A DMAR table with one row per population. `term` names the scenario.
#'   `true_R2` is its generating latent R-squared. `power` is the number of
#'   rejections divided by all attempted studies. Under a true zero effect
#'   this estimates the false-positive probability. `tests_returned` shows
#'   how many studies provided an evaluable test. `interval_availability`
#'   is the proportion returning both endpoints, and `coverage_all` is the
#'   proportion of attempts returning an interval that covers the true value.
#'   `coverage_conditional` uses only returned intervals. Its difference
#'   from the requested confidence level is `coverage_error_conditional`.
#'   `mean_width` averages full widths over returned intervals, and
#'   `width_assurance` is the proportion of all attempts returning an
#'   interval at or below the target width. Columns ending in `_mcse`
#'   give Monte Carlo standard errors. `power_change`, `mean_width_change`
#'   and `width_assurance_change` subtract the planning row from the
#'   corresponding scenario result. Positive width change means a wider
#'   interval. Their Monte Carlo standard errors use independent samples in
#'   the two rows being compared. When a plan supplied a target power or
#'   assurance, `power_minus_target` or `width_assurance_minus_target` gives
#'   the signed difference from that target. `mean_width_minus_target`
#'   compares the average returned width with the requested full width. Compare
#'   coverage alongside width when interpreting accuracy. Binomial Monte Carlo
#'   standard errors are plug-in estimates and equal zero when every attempt
#'   or no attempt has the event, even with a small simulation.
#' @details Samples are generated independently in scenario order at the same
#'   sample size. Input parameter estimates are treated as population values.
#'   The alternatives are researcher-specified possibilities for the data-
#'   generating process and their results do not incorporate uncertainty about
#'   how likely each possibility is. The fitted-SEM, generation and
#'   profile-likelihood restrictions are described in [ss_aipe_sem_R2()].
#'   The example requires the suggested \pkg{lavaan} package.
#' @seealso [ci_sem_R2()], [ss_power_sem_R2()], [ss_aipe_sem_R2()]
#' @examples
#' # Compare a weak association with the joint null for two latent predictors.
#' # Each standardized measurement has error variance .20 in both populations.
#' model <- "X =~ 1*x; Z =~ 1*z; Y =~ 1*y
#'           x ~~ .20*x; z ~~ .20*z; y ~~ .20*y; Y ~ X + Z"
#' population <- function(r) {
#'   S <- diag(3)
#'   dimnames(S) <- rep(list(c("x", "z", "y")), 2)
#'   S["x", "y"] <- S["y", "x"] <- r
#'   lavaan::sem(model, sample.cov = S, sample.nobs = 1000,
#'               sample.cov.rescale = FALSE)
#' }
#' # Two attempts demonstrate the counts. Increase G for a design decision.
#' result <- ss_sem_R2_sensitivity(
#'   population(.10), list(zero_effect = population(0)),
#'   specified_N = 160, width = .25, G = 2, seed = 113
#' )
#' as.data.frame(result)[c(
#'   "term", "true_R2", "mean_estimate", "attempted", "tests_returned",
#'   "intervals_returned", "width_assurance"
#' )]
#' @md
#' @export
ss_sem_R2_sensitivity <- function(fit, scenarios = list(), specified_N = NULL,
                                  outcome = NULL, width = NULL,
                                  conf_level = NULL, alpha_level = NULL,
                                  G = 100L, seed = NULL) {
  plan <- attr(fit, "planning", exact = TRUE)
  if (!is.null(plan)) {
    if (!is.list(plan) || !inherits(plan$fit, "lavaan")) {
      .dmar_refuse_argument(
        "Supply a fitted lavaan SEM or a latent R-squared plan.",
        arg = "fit"
      )
    }
    fit <- plan$fit
    if (is.null(specified_N)) specified_N <- plan$necessary_N
    if (is.null(outcome)) outcome <- plan$outcome
    if (is.null(width)) width <- plan$width
    if (is.null(conf_level)) conf_level <- plan$conf_level
    if (is.null(alpha_level)) alpha_level <- plan$alpha_level
  }
  if (is.null(specified_N) ||
        (length(specified_N) == 1L && is.na(specified_N))) {
    .dmar_refuse_argument(
      "Supply 'specified_N' for a fitted model or a plan without a selected N.",
      arg = "specified_N"
    )
  }
  specified_N <- .dmar_check_count(specified_N, "specified_N", min = 2L)
  G <- .dmar_check_count(G, "G", min = 2L)
  if (is.null(conf_level)) conf_level <- 0.95
  if (is.null(alpha_level)) alpha_level <- 0.05
  .dmar_check_conf_level(conf_level)
  .dmar_check_alpha_level(alpha_level)
  if (!is.null(width)) .dmar_check_width(width, "latent R-squared")
  .dmar_check_seed(seed)

  if (inherits(scenarios, "lavaan")) scenarios <- list(alternative = scenarios)
  if (!is.list(scenarios) || (length(scenarios) && (
    is.null(names(scenarios)) ||
      anyNA(names(scenarios)) || any(!nzchar(trimws(names(scenarios)))) ||
      anyDuplicated(names(scenarios)) || "planning" %in% names(scenarios) ||
      !all(vapply(scenarios, inherits, logical(1), what = "lavaan"))
  ))) {
    .dmar_refuse_argument(
      paste(
        "Supply a named list of fitted lavaan alternatives with unique",
        "scenario names. The first result already uses 'planning'."
      ),
      arg = "scenarios"
    )
  }
  populations <- c(list(planning = fit), scenarios)
  setups <- lapply(populations, function(population) {
    .sem_R2_plan_setup(fit, outcome = outcome, population_fit = population)
  })
  .dmar_local_seed(seed)
  rows <- lapply(setups, function(setup) {
    .sem_R2_plan_at_N(setup, specified_N, G, conf_level, alpha_level,
      width = width, intervals = TRUE
    )
  })
  out <- cbind(term = names(populations), do.call(rbind, rows))
  rownames(out) <- NULL
  out$alpha_level <- alpha_level
  if (!is.null(width)) {
    out$width <- width
    out$mean_width_minus_target <- out$mean_width - width
  }
  if (!is.null(plan$desired_power)) {
    out$power_minus_target <- out$power - plan$desired_power
  }
  if (!is.null(plan$assurance)) {
    out$width_assurance_minus_target <- out$width_assurance - plan$assurance
  }
  out$coverage_error_conditional <- out$coverage_conditional - conf_level
  out$interval_availability_mcse <- sqrt(out$interval_availability*
                                           (1 - out$interval_availability)/G)
  difference_mcse <- function(se, change) {
    answer <- sqrt(se^2 + se[1L]^2)
    if (is.finite(change[1L])) answer[1L] <- 0
    answer
  }
  out$power_change <- out$power - out$power[1L]
  out$mean_width_change <- out$mean_width - out$mean_width[1L]
  out$width_assurance_change <- out$width_assurance - out$width_assurance[1L]
  out$power_change_mcse <- difference_mcse(out$power_mcse, out$power_change)
  out$mean_width_change_mcse <- difference_mcse(
    out$mean_width_mcse,
    out$mean_width_change
  )
  out$width_assurance_change_mcse <- difference_mcse(
    out$width_assurance_mcse,
    out$width_assurance_change
  )
  .as_dmar_tbl(out, conf_level = conf_level)
}
