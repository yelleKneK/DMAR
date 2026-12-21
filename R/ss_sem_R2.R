#' Plan Sample Size for a Latent Regression R Squared
#'
#' Evaluate candidate sample sizes for the joint test of zero latent regression
#' slopes or for accuracy in parameter estimation (AIPE). Both functions take
#' a fitted SEM and repeatedly refit its measurement and structural model.
#'
#' @param fit A fitted model supported by \code{\link{ci_sem_R2}}. The model-
#'   implied covariance and means define the planning population. Supply a
#'   pilot fit or fit the intended model to hypothesized population moments.
#' @param candidate_N Vector of total sample sizes to evaluate. Each must
#'   exceed the number of observed variables. A single value evaluates a
#'   design at a fixed sample size.
#' @param outcome Name of the latent outcome. May be omitted when the model
#'   has one latent regression outcome.
#' @param desired_power Desired probability of returning a joint zero-slopes
#'   likelihood-ratio test that rejects at \code{alpha_level}.
#' @param alpha_level Significance level of the joint test. There is one
#'   degree of freedom per freely estimated predictor slope.
#' @param width Target full interval width, in squared-correlation units.
#'   For example, .20 means that the upper and lower limits differ by .20.
#' @param conf_level Nominal confidence level for the profile interval.
#' @param assurance Desired probability that an attempted study returns two
#'   limits at most \code{width} apart. Default .80. An attempt that returns
#'   no interval counts as not meeting the target. With \code{NULL}, select
#'   on mean full width among the intervals returned. An attempt without an
#'   interval has no observed width and does not enter that mean, so this
#'   conditional criterion can select a size at which many attempts return
#'   no interval. A warning then states how many attempts at the selected
#'   size returned no interval.
#' @param G Number of attempted studies per candidate sample size. With
#'   \code{G = 100}, the Monte Carlo standard error of a probability near .50
#'   is .05. Endpoint profiling can require many constrained fits per study.
#' @param seed Optional integer seed. Supplying a seed restores the caller's
#'   random number state on return.
#'
#' @details Participants are independent draws from a multivariate normal
#'   population. Complete-data sample covariances and, where applicable, means
#'   are drawn from their joint sampling distribution. There are no fixed
#'   observed predictors, auxiliary variables, or simulated missing responses.
#'   A pilot fit obtained by full-information ML can supply population moments
#'   for this complete-data design. Input parameter values are treated as known.
#'   An alternative generating fit can be evaluated at the selected sample
#'   size with \code{\link{ss_sem_R2_sensitivity}}.
#'
#'   Power uses the unrestricted fit and its joint zero-slopes restriction.
#'   At a population R squared of zero, the rejection rate estimates the
#'   false-positive probability. The AIPE planner uses the same profile
#'   endpoints as \code{\link{ci_sem_R2}}. With two or more slopes, an
#'   interval starts at zero whenever the joint test retains zero at the
#'   interval's confidence level. Weak measurement can yield unusable fits or
#'   endpoints, and those attempts return no interval. Estimated coverage,
#'   availability and width should be considered together when judging
#'   accuracy. For the selected size, lines beneath the table state the
#'   attempted studies, how many returned an interval and why the others did
#'   not, the mean full width among those returned, and how many attempts
#'   returned an interval meeting the target. Under weak measurement, a size
#'   chosen by mean width alone can leave many planned studies without an
#'   interval. The simulations can assess coverage under the supplied
#'   population but cannot guarantee nominal coverage under other
#'   populations.
#'
#'   The first candidate in ascending order reaching the specified criterion
#'   is selected. Candidates have independent Monte Carlo draws. Neighboring
#'   sample sizes can cross the target because of simulation error. Re-evaluate
#'   promising sizes with more attempts and a fresh seed. The example requires
#'   the suggested \pkg{lavaan} package.
#' @return A DMAR table with one row per candidate. \code{necessary_N} repeats
#'   the smallest evaluated size meeting the criterion, or is missing if none
#'   qualified. \code{specified_N} is the size evaluated on that row.
#'   \code{true_R2} is the generating population value.
#'   \code{estimates_returned}, \code{tests_returned}, and
#'   \code{intervals_returned} count available results. \code{power} divides
#'   rejections by all attempts. For AIPE, \code{interval_availability}
#'   divides the intervals returned by all attempts, \code{mean_width}
#'   averages full widths among returned intervals, \code{width_assurance}
#'   divides the number meeting the width target by all attempts, and
#'   \code{covered_and_narrow} counts intervals that both covered the truth
#'   and met the target.
#'   \code{coverage_conditional} is coverage among intervals returned, while
#'   \code{coverage_all} is the chance an attempt returns a covering interval.
#'   \code{endpoint_failed} counts numerical endpoint failures after a
#'   successful test. Columns ending in \code{_mcse} estimate Monte
#'   Carlo standard errors. A zero estimated probability standard error at
#'   zero or all successes reflects the plug-in formula. The paired columns
#'   ending in \code{_mc_lower} and \code{_mc_upper} give exact binomial
#'   95 percent Monte Carlo intervals for rejection, interval availability,
#'   width assurance, and coverage conditional on obtaining an interval.
#'   These quantify simulation uncertainty at each evaluated size. The lines
#'   printed beneath an AIPE plan are kept in its \code{analysis_notes}
#'   attribute. The power-only planner skips latent R-squared interval
#'   calculations.
#' @references Lai, K., & Kelley, K. (2011). Accuracy in parameter estimation
#'   for targeted effects in structural equation modeling: Sample size planning
#'   for narrow confidence intervals. \emph{Psychological Methods, 16},
#'   127--148.
#'   \doi{10.1037/a0021764}
#' @seealso \code{\link{ci_sem_R2}}, \code{\link{ss_sem_R2_sensitivity}},
#'   \code{\link{ss_aipe_R2}}, \code{\link{ss_power_R2}}.
#' @examples
#' # Use correlations among three cognitive tests as pilot moments. Assume a
#' # measurement error variance of .20 for each standardized score.
#' scores <- holzinger_swineford[c("t1_visual_perception", "t2_cubes",
#'                                 "t10_addition")]
#' S <- stats::cor(scores)
#' dimnames(S) <- rep(list(c("visual", "cubes", "addition")), 2)
#' model <- "V =~ 1*visual; C =~ 1*cubes; A =~ 1*addition
#'           visual ~~ .20*visual; cubes ~~ .20*cubes; addition ~~ .20*addition
#'           A ~ V + C"
#' fit <- lavaan::sem(model, sample.cov = S, sample.nobs = nrow(scores),
#'                    sample.cov.rescale = FALSE)
#' # Two attempts illustrate the output. Increase G for a design decision.
#' p <- ss_power_sem_R2(fit, candidate_N = c(100, 300), G = 2, seed = 113)
#' as.data.frame(p)[c("specified_N", "tests_returned", "power", "power_mcse")]
#' a <- ss_aipe_sem_R2(fit, candidate_N = 100, width = .25, G = 2, seed = 113)
#' # Attempts without an interval count against availability and assurance.
#' as.data.frame(a)[c("attempted", "intervals_returned",
#'                    "interval_availability", "coverage_all",
#'                    "width_assurance")]
#' @name ss_sem_R2
NULL

#' @rdname ss_sem_R2
#' @export
ss_power_sem_R2 <- function(fit, candidate_N, outcome = NULL,
                            desired_power = 0.80, alpha_level = 0.05,
                            G = 100L, seed = NULL) {
  .dmar_check_desired_power(desired_power)
  .sem_R2_plan_grid(
    fit, candidate_N, outcome, desired_power, alpha_level,
    NULL, 0.95, NULL, G, seed
  )
}

#' @rdname ss_sem_R2
#' @export
ss_aipe_sem_R2 <- function(fit, candidate_N, width, outcome = NULL,
                           conf_level = 0.95, assurance = 0.80,
                           alpha_level = 0.05, G = 100L, seed = NULL) {
  .dmar_check_width(width, "latent R squared")
  .dmar_check_assurance(assurance)
  .sem_R2_plan_grid(
    fit, candidate_N, outcome, NULL, alpha_level,
    width, conf_level, assurance, G, seed
  )
}

.sem_R2_plan_grid <- function(fit, candidate_N, outcome, desired_power,
                              alpha_level, width, conf_level,
                              assurance, G, seed) {
  .dmar_check_alpha_level(alpha_level)
  .dmar_check_conf_level(conf_level)
  .dmar_check_count(G, "G", min = 2L)
  .dmar_local_seed(seed)
  if (!is.numeric(candidate_N) || !length(candidate_N) ||
        !is.null(dim(candidate_N))) {
    .dmar_refuse_argument(
      "Supply a numeric vector of candidate sample sizes.", arg = "candidate_N"
    )
  }
  setup <- .sem_R2_plan_setup(fit, outcome)
  sizes <- sort(unique(vapply(
    candidate_N, .dmar_check_count, integer(1L),
    arg = "candidate_N", min = ncol(setup$sigma) + 1L
  )))
  intervals <- !is.null(width)
  results <- do.call(rbind, lapply(sizes, function(N) {
    .sem_R2_plan_at_N(setup, N, G, conf_level, alpha_level, width, intervals)
  }))
  if (!intervals) {
    qualifies <- results$power >= desired_power
  } else if (is.null(assurance)) {
    qualifies <- results$mean_width <= width
  } else {
    qualifies <- results$width_assurance >= assurance
  }
  selected <- sizes[which(qualifies)][1L]
  results <- cbind(necessary_N = selected, results)
  results$alpha_level <- alpha_level
  if (!intervals) {
    results$desired_power <- desired_power
    results <- results[c(
      "necessary_N", "specified_N", "true_R2", "alpha_level",
      "desired_power", "attempted", "estimates_returned", "tests_returned",
      "rejected", "power", "power_mcse", "power_mc_lower", "power_mc_upper",
      "mean_estimate", "bias"
    )]
  } else {
    results <- .sem_R2_availability_columns(results)
    results$width <- width
    if (!is.null(assurance)) results$assurance <- assurance
  }
  out <- .as_dmar_tbl(results, conf_level = if (intervals) conf_level)
  attr(out, "planning") <- list(
    fit = fit, outcome = setup$outcome, necessary_N = selected,
    conf_level = conf_level, alpha_level = alpha_level, width = width,
    assurance = assurance, desired_power = desired_power
  )
  if (intervals && !is.na(selected)) {
    out <- .sem_R2_plan_selected(
      out, results[results$specified_N == selected, ], width, assurance
    )
  }
  out
}

# Monte Carlo uncertainty in the proportion of attempts that returned an
# interval, placed beside that proportion.
.sem_R2_availability_columns <- function(results) {
  returned <- results$intervals_returned
  attempted <- results$attempted
  limits <- vapply(seq_along(returned), function(i) {
    unname(stats::binom.test(returned[i], attempted[i],
                             conf.level = 0.95)$conf.int)
  }, numeric(2L))
  p <- results$interval_availability
  added <- data.frame(
    interval_availability_mcse = sqrt(p*(1 - p)/attempted),
    interval_availability_mc_lower = limits[1L, ],
    interval_availability_mc_upper = limits[2L, ]
  )
  at <- match("interval_availability", names(results))
  cbind(results[seq_len(at)], added, results[-seq_len(at)])
}

# The lines printed beneath an AIPE plan state, for the selected size, how
# many attempts returned an interval and why the others did not, the mean
# full width of those returned, and how many attempts met the width target.
# With assurance = NULL the size is chosen on the mean width of returned
# intervals alone, so a warning states how many attempts it leaves without
# an interval.
.sem_R2_plan_selected <- function(out, row, width, assurance) {
  attempted <- row$attempted
  returned <- row$intervals_returned
  without <- attempted - returned
  reasons <- sprintf(
    "%d with an endpoint failure, %d without a usable fit or test",
    row$endpoint_failed, without - row$endpoint_failed
  )
  criterion <- if (is.null(assurance)) {
    "mean full width among returned intervals"
  } else {
    sprintf("width assurance of at least %s", format(assurance))
  }
  met <- sprintf(
    "%d of %d attempts returned an interval no wider than %s.",
    row$width_attained, attempted, format(width)
  )
  notes <- c(
    sprintf("N = %d selected on %s.", row$specified_N, criterion),
    if (without > 0L) {
      sprintf("%d of %d attempts returned an interval (%s).",
              returned, attempted, reasons)
    } else {
      sprintf("All %d attempts returned an interval.", attempted)
    },
    if (returned > 0L) {
      sprintf("Mean full width of the %d returned intervals: %s.",
              returned, formatC(row$mean_width, format = "f", digits = 3))
    },
    met
  )
  out <- .dmar_add_notes(out, notes)
  if (is.null(assurance) && without > 0L) {
    .dmar_warn(
      c(
        sprintf(
          "At the selected N = %d, %d of %d attempted studies returned no ",
          row$specified_N, without, attempted
        ),
        sprintf("interval (%s). ", reasons),
        "They have no width and are not in mean_width. ", met,
        " Supply assurance to count an attempt without an interval as ",
        "not meeting the target."
      ),
      "result_qualified"
    )
  }
  out
}
