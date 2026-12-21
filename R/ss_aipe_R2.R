#' Sample Size for a Narrow Confidence Interval for the Squared Multiple
#' Correlation Coefficient
#'
#' @description
#' Plans total sample size for a confidence interval for population
#' \eqn{R^2}. Specify a target mean width, or supply \code{assurance} to
#' target the probability that an interval will be no wider than the specified
#' full width. Monte Carlo simulation is the default for supported full-width
#' plans because the analytical approximation does not perform uniformly
#' across population values and design settings (Kelley, 2008).
#'
#' @param true_R2 Population squared multiple correlation coefficient the
#'   sample size is planned for. The planner treats this value as the truth;
#'   \code{\link{ss_aipe_R2_sensitivity}} shows what the plan delivers when
#'   the truth (\code{true_R2} there) differs from the value planned with
#'   (\code{supposed_R2} there).
#' @param conf_level Nominal confidence level of the interval for population
#'   \eqn{R^2} (default .95).
#' @param width Target interval width in squared-correlation units. For
#'   example, .20 is the full distance between the limits when
#'   \code{which_width = "Full"}.
#' @param random_predictors Logical. Use \code{TRUE} (default) for predictors
#'   sampled with the participants and \code{FALSE} to condition on a fixed
#'   predictor design. See \emph{Random and fixed predictors}.
#' @param which_width Which width \code{width} refers to: \code{"Full"}
#'   (the default), the full width of the confidence interval;
#'   \code{"Lower"}, the distance from the planning value of sample
#'   \eqn{R^2} to the lower limit; or \code{"Upper"}, the distance from
#'   the upper limit to the planning value. For both predictor designs,
#'   that value is \code{\link{expected_R2}}, the mean under random
#'   sampling of the predictors and outcome. With fixed predictors the
#'   interval inverts the conditional noncentral \emph{F} distribution
#'   at this same value. The mean sample \eqn{R^2} conditional on a
#'   particular design matrix can differ. An abbreviation such as
#'   \code{"L"} stands for the value it begins. With a half-width, the
#'   function returns the smallest \emph{N} such that the distance is no
#'   larger than \code{width} at that \emph{N} and at every larger sample
#'   size. (The search begins at \eqn{N = 2p + 3}, so no such plan is
#'   smaller.) The distance to the upper limit does not fall steadily as
#'   \emph{N} grows. With several predictors and a small \emph{N} the
#'   expected sample \eqn{R^2} is well above the population value and the
#'   upper limit is close to that expected value or below it, so the
#'   distance is small or negative; it rises to a maximum as \emph{N}
#'   grows and then falls.
#'   \code{\link{expected_R2}} and \code{\link{ci_R2}} give the distance
#'   at any \emph{N}.
#'   To confirm that the distance stays within \code{width}, the search
#'   needs limits at sample sizes several times the plan. If that bound
#'   exceeds 10,000,000 or the limits cannot be evaluated there, the
#'   function refuses the half-width request. For fixed predictors the
#'   noncentral \emph{F} inversion uses a positive mixture of central beta
#'   probabilities at large noncentralities (see \code{\link{ci_nc_F}}).
#'   \code{assurance} can be used only with \code{"Full"}: given with
#'   \code{"Lower"} or \code{"Upper"} it is refused with an error, because
#'   the assurance step does not deliver the requested probability for a
#'   half-width. \code{method = "simulation"} is refused with a half-width as
#'   well.
#' @param p Number of predictors, excluding the intercept.
#' @param assurance Desired probability of obtaining a full interval no wider
#'   than \code{width}. For example, .80 targets a sufficiently narrow
#'   interval in 80 percent of replications with two finite limits. The
#'   default \code{NULL} plans for the expected width. See \emph{Checking
#'   a plan} to estimate success across all planned studies. Simulation accepts
#'   probabilities in (0, 1). The published analytic assurance calculation
#'   requires a probability of at least 0.50 and less than one.
#' @param method Sample-size computation. The default is \code{"simulation"}
#'   for full widths below one and population \eqn{R^2} strictly between
#'   zero and one. Half-widths and the other supported boundary cases
#'   default to \code{"analytic"}. Explicit simulation requires a
#'   supported full width. Use \code{"analytic"} for the approximation.
#' @param tol Numerical tolerance for the analytical width comparisons and
#'   iterative calculations. Monte Carlo precision depends on the number of
#'   simulated data sets.
#' @param G_initial Number of simulated data sets per candidate sample size in
#'   the initial Monte Carlo search (default 500).
#' @param G Number of simulated data sets per candidate sample size in the
#'   final search (default 10,000). Explicit simulation counts apply only to
#'   simulation-based plans.
#' @param seed Optional whole-number seed for the entire simulation search.
#'   With the default \code{NULL}, the search draws from the current stream.
#'   A supplied seed reproduces the search under the same generator and
#'   restores the caller's random number state on exit. Analytical plans
#'   draw no random numbers.
#'
#' @section Random and fixed predictors:
#' In an observational study that recruits a new sample of people, their
#' ages, test scores, and other measured predictors generally change from
#' one study to the next. This common social-science design calls for
#' \code{random_predictors = TRUE}. The interval allows for sampling both
#' the predictors and the outcome under joint multivariate normality.
#'
#' With \code{random_predictors = FALSE}, repeated studies use the same
#' predictor values and allocation. Assigned dose levels with a fixed number
#' of participants per dose are one example. Conditioning inference on a
#' specified design matrix is another. The interval uses the conditional
#' noncentral \emph{F} distribution under a linear model with independent
#' normal errors of constant variance. Choose the design that matches the
#' inference to be made. Measuring predictors before measuring the outcome
#' still allows those predictors to vary across new samples. The analytical
#' planner uses the random-design mean of sample \eqn{R^2} as a working value
#' for both designs (Kelley, 2008; Kelley and Maxwell, 2008).
#'
#' @section Choosing a planning method:
#' The width of an interval depends on the observed sample \eqn{R^2}. At the
#' same sample size, the widest interval can occur at an interior value. Its
#' location changes with sample size and the number of predictors. In turn,
#' the population \eqn{R^2} determines how often different observed values
#' occur. This helps explain why the analytical approximation can be
#' conservative in some settings and fall short in others. Kelley (2008,
#' Figure 1 and pp. 534--537) develops the random-predictor procedure and
#' describes refinement by Monte Carlo simulation.
#'
#' The search uses the interval width at the expected sample \eqn{R^2}
#' to find a starting sample size. It then brackets the simulation target
#' and refines the bracket at integer sample sizes. If it cannot locate
#' a starting size through 10,000,000 observations or bracket the target
#' in the simulation, it reports the search limit.
#' The initial search uses \code{G_initial} data sets per candidate size.
#' The final search uses \code{G}. The selected size is an estimate of where
#' the target is reached. This can require fitting thousands of regressions.
#' \code{method = "analytic"} is useful for a quick analytical estimate. For
#' a study based on that estimate, validate the mean width or attained
#' assurance by simulation at the proposed sample size under the intended
#' predictor design.
#'
#' @section Checking a plan:
#' For a full-width plan, use \code{\link{ss_aipe_R2_sensitivity}} with
#' \code{specified_N} to check the proposed sample size and nearby sizes.
#' For expected width, examine \code{mean_ci_width}. For assurance, count
#' how often the specified width is attained. Set both \code{random_predictors}
#' and \code{generate_random_predictors} to \code{TRUE} for a random design
#' or both to \code{FALSE} for a fixed design. In the latter case the
#' sensitivity function holds a calibrated predictor matrix fixed across
#' replications and resamples the outcome. It does not take a user-supplied
#' design matrix. Repeat the check over plausible population values if the
#' planning value is uncertain.
#'
#' At small population effects the analytical assurance target can differ
#' materially from realized success. With three random normal predictors,
#' population R-squared .02, a .50 full-width target and .80 assurance, the
#' analytical procedure selects 19 cases. With 19 cases, by the exact
#' distribution of the sample \eqn{R^2}, an interval has two finite limits
#' with probability .979 and meets the target with probability .668, or
#' .682 among the intervals with two finite limits.
#'
#' The search with \code{method = "simulation"} uses widths from replications
#' with two finite limits. Its assurance criterion is the proportion meeting
#' the width target \emph{among those intervals}. If every planned study
#' counts, divide the number meeting the width target by the number
#' attempted. The example below shows both denominators. Report how many
#' intervals were available. An independent simulation at the chosen sample
#' size and its predecessor helps assess uncertainty in the recommendation.
#'
#'
#' Supply \code{seed} to reproduce a Monte Carlo search. Report the replication
#' counts and, for assurance, a binomial Monte Carlo interval for the
#' estimated probability. Increase the replication count when uncertainty
#' about that probability could change the choice of sample size.
#' The \code{planning_inputs} attribute records population R-squared, design,
#' width and assurance. \code{glance()} exposes the scalar inputs.
#'
#' @return
#' A 1-row \code{data.frame} with columns \code{term} and \code{value}.
#' The \code{term} value is \code{"necessary_N"} and \code{value} is the
#' planned total sample size. An analytical full-width plan carries a note
#' about simulation validation, shown when the result is printed.
#'
#' @template fitted_table_value
#' @references
#' Algina, J. & Olejnik, S. (2000). Determining sample size for accurate
#' estimation of the squared
#' multiple correlation coefficient. \emph{Multivariate Behavioral Research,
#' 35}, 119--137.
#'   \doi{10.1207/s15327906mbr3501_5}
#'
#' Kelley, K. (2007). Confidence intervals for standardized effect sizes:
#'   Theory, application, and implementation. \emph{Journal of Statistical
#'   Software, 20}(8), 1--24. \doi{10.18637/jss.v020.i08}
#'
#' Kelley, K. (2008). Sample size planning for the squared multiple
#'   correlation coefficient: Accuracy in parameter estimation via narrow
#'   confidence intervals. \emph{Multivariate Behavioral Research, 43},
#'   524--555. \doi{10.1080/00273170802490632}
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
#' \code{\link{ci_R2}}, \code{\link{expected_R2}},
#' \code{\link{ss_aipe_R2_sensitivity}}
#'
#' @examples
#' # Measured predictors vary across new samples of participants. The small
#' # replication counts keep this example quick.
#' plan <- ss_aipe_R2(
#'   true_R2 = 0.12, p = 3, width = 0.50, assurance = 0.80,
#'   G_initial = 50L, G = 200L, seed = 113
#' )
#' plan
#'
#' # At a specified sample size, estimate assurance using a fresh seed.
#' # Use more replications for a reported study plan.
#' check <- ss_aipe_R2_sensitivity(
#'   true_R2 = 0.12, p = 3, width = 0.50, specified_N = plan[["value"]],
#'   random_predictors = TRUE, generate_random_predictors = TRUE,
#'   G = 200L, seed = 115, progress = FALSE
#' )
#' run <- attr(check, "simulation")
#' run[["width_target_probability"]] # Among intervals with two finite limits
#' met <- if (run[["returned"]] > 0L) {
#'   round(run[["width_target_probability"]]*run[["returned"]])
#' } else {
#'   0L
#' }
#' met/run[["attempted"]] # Across all planned studies
#' stats::binom.test(met, run[["attempted"]])[["conf.int"]]
#' @keywords design
#'
#' @seealso \code{\link{design_consequences}} for what a chosen design delivers:
#'   power, the Type S (sign) and Type M (exaggeration) errors of the
#'   significance filter, and the expected confidence interval width.
#'
#' @export

ss_aipe_R2 <- function(
  true_R2 = NULL, conf_level = 0.95, width = NULL,
  random_predictors = TRUE,
  which_width = "Full", p = NULL, assurance = NULL,
  method = "simulation", tol = 1e-09, G_initial = 500L,
  G = 10000L, seed = NULL
) {
  # Inside the planner, ci_R2() is the version the procedure uses: an
  # interval at a planning value at which the upper limit is undefined is
  # taken as running from 0 to 0 (.ci_R2_planning(), R/R2_internals.R).
  ci_R2 <- .ci_R2_planning
  .dmar_check_conf_level(conf_level)
  .dmar_check_seed(seed)
  if (!is.null(width)) .dmar_check_width(width)
  .dmar_check_assurance(assurance)
  .dmar_check_numbers("ss_aipe_R2", c("true_R2", "p"))
  which_width <- .match_which_width(which_width)
  supports_simulation <- which_width == "Full" && !isTRUE(true_R2 == 0) &&
    !isTRUE(width >= 1)
  if (missing(method) && !supports_simulation) method <- "analytic"
  method <- .ss_aipe_method(method, "ss_aipe_R2")
  simulate <- method == "simulation"
  if (simulate && !supports_simulation) {
    .dmar_refuse_argument(
      paste0(
        "Simulation requires which_width = 'Full', a positive ",
        "population squared correlation and a width below one."
      ),
      arg = "method"
    )
  }
  plan_table <- function(x) {
    attr(x, "planning_inputs") <- list(
      true_R2 = true_R2, p = p,
      random_predictors = random_predictors, which_width = which_width,
      width = width, assurance = assurance
    )
    out <- .as_dmar_tbl(x, conf_level = conf_level, subclass = "dmar_ss_aipe")
    .ss_aipe_plan_record(out, method)
  }
  given_counts <- c(G_initial = !missing(G_initial), G = !missing(G))
  G_initial <- .dmar_check_count(G_initial, "G_initial")
  G <- .dmar_check_count(G, "G")
  if (!simulate && any(given_counts)) {
    .dmar_refuse_argument(
      c(
        "Simulation counts require a simulation-based full-width plan ",
        "with method = 'simulation'."
      ),
      arg = names(given_counts)[given_counts]
    )
  }
  # The iterative search calls ci_R2() (and through it ci_nc_F())
  # repeatedly with intermediate trial values of N. For early values of N
  # the noncentral F lower limit is often clamped to 0, which ci_nc_F()
  # signals with a warning of class dmar_nc_F_clamp. Those sample sizes do
  # not bear on the plan, so the warnings are muffled during the search
  # (withCallingHandlers() below). When the function returns a plan, the
  # interval it was planned on, at the expected sample R2 for the returned
  # N, is formed once more (via on.exit(), so that every return path is
  # covered, with returnValue() giving the plan), and a warning is given
  # only if its lower limit is clamped. Random-predictor limits do not use
  # ci_nc_F().
  on.exit(
    {
      plan <- returnValue(NULL)
      if (!simulate && is.data.frame(plan) &&
            identical(plan[["term"]][1L], "necessary_N") &&
            !isTRUE(random_predictors)) {
        N_plan <- plan[["value"]][1L]
        clamp <- new.env(parent = emptyenv())
        clamp$fired <- FALSE
        withCallingHandlers(
          ci_R2(
            R2 = Expected_R2(true_R2 = true_R2, N = N_plan, p = p),
            conf_level = NULL, alpha_lower = alpha_lower,
            alpha_upper = alpha_upper, N = N_plan, p = p,
            random_predictors = FALSE
          ),
          warning = function(w) {
            if (inherits(w, "dmar_nc_F_clamp")) clamp$fired <- TRUE
            invokeRestart("muffleWarning")
          }
        )
        if (clamp[["fired"]]) {
          .dmar_warn(c(
            "ss_aipe_R2(): at the returned sample size, N = ", N_plan,
            ", the lower confidence limit for the squared multiple ",
            "correlation at the expected sample R2 is 0, because the F ",
            "statistic is below the critical value of the central F (see ",
            "?ci_nc_F); the width planned for is that of an interval whose ",
            "lower limit is 0."
          ), "nc_F_clamp", N = N_plan)
        }
      }
    },
    add = TRUE
  )

  withCallingHandlers(
    {
      ################# ss_aipe_R2 #################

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
      if (is.null(true_R2)) {
        .dmar_refuse_argument(
          base::c(
            "You need to specify the population squared multiple ",
            "correlation coefficient, 'true_R2'."
          ),
          arg = "true_R2"
        )
      }
      if (is.null(width)) {
        .dmar_refuse_argument(
          base::c(
            "You need to specify 'width', the width of the confidence ",
            "interval the sample size is planned for (see 'which_width')."
          ),
          arg = "width"
        )
      }
      if (!is.null(assurance)) {
        if (!simulate && assurance < 0.5) {
          .dmar_refuse_argument(
            base::c(
              "Analytic R-squared assurance requires 0.50 <= assurance < ",
              "1. Simulation supports targets in (0, 1)."
            ),
            arg = "assurance"
          )
        }
        # The assurance step is for the full width. Applied to a half-width it
        # does not deliver the probability asked for: for the distance to the
        # lower limit the plan is often the plan without assurance, with a
        # realized probability near one half, and for the distance to the upper
        # limit with fixed predictors a plan can realize far less than a
        # requested .99. The combination is refused before the search starts.
        if (which_width != "Full") {
          .dmar_refuse_argument(
            c(
              base::paste0(
                "'assurance' can be used only with which_width = ",
                "\"Full\": for a "
              ),
              "half-width (which_width = \"", which_width, "\") the assurance ",
              "step does not deliver the requested probability."
            ),
            arg = c("assurance", "which_width")
          )
        }
      }
      Expected_R2 <- function(true_R2, N, p) {
        # gsl::hyperg_2F1(1, 1, 0.5 * (N + 1), true_R2) is another way to
        # obtain this 2F1 value; computed in base R via .hyperg_2F1() (no GSL
        # system dependency; see R/R2_internals.R).
        Value <- 1 - ((N - p - 1)/(N - 1))*(1 - true_R2)*
          .hyperg_2F1(1, 1, 0.5*(N + 1), true_R2)
        Value <- max(0, Value)
        Value
      }
      find_population_R2 <- function(E_R2_low = certainty_limit_lower,
                                     E_R2_up = certainty_limit_upper, N = N,
                                     p = p) {
        True_vals <- seq(0.001, 0.999, 0.001)
        Exp_vals <- rep(NA, length(True_vals))
        for (i in seq_along(True_vals)) {
          Exp_vals[i] <- Expected_R2(True_vals[i], N, p)
        }
        # The published search matches each expectation, rounded to two
        # decimals, against the grid of expected values rounded to three. When
        # a target lies outside the grid's expectations there is no match (a
        # one-sided lower limit of 0 with a small population R2: even at a
        # population value of .001 the expected R2 is about p / (N - 1)), and
        # optimize() stops with "invalid 'xmin' value" when given a missing
        # bound. A missing match is replaced by the end of the grid when the
        # target is beyond it and by the grid value with the nearest
        # expectation otherwise. A match that is found is used as it is.
        lo <- mean(True_vals[match(round(E_R2_low, 2), round(Exp_vals, 3))])
        up <- mean(True_vals[match(round(E_R2_up, 2), round(Exp_vals, 3))])
        if (is.na(lo)) {
          lo <- if (E_R2_low <= min(Exp_vals)) {
            min(True_vals)
          } else {
            True_vals[which.min(abs(Exp_vals - E_R2_low))]
          }
        }
        if (is.na(up)) {
          up <- if (E_R2_up >= max(Exp_vals)) {
            max(True_vals)
          } else {
            True_vals[which.min(abs(Exp_vals - E_R2_up))]
          }
        }
        c(lo, up)
      }
      alpha_lower <- alpha_upper <- (1 - conf_level)/2
      # The random-predictor limits at the expected sample R2 for N, from the
      # helper that skips ci_R2()'s data frame, or from ci_R2() itself when the
      # helper returns NA (a limit that does not exist). The upper limit can be
      # NA, and a width computed from it is then not accepted. Limits in the
      # wrong order are never accepted: they would give a negative width, which
      # is at or below every width asked for.
      random_limits_at <- function(R2_hat, N) {
        lims <- .ci_R2_random_limits_fast(
          R2_hat, N, p, alpha_lower,
          alpha_upper
        )
        if (anyNA(lims)) {
          CI_1 <- ci_R2(
            R2 = R2_hat, alpha_lower = alpha_lower,
            alpha_upper = alpha_upper, N = N, p = p,
            random_predictors = TRUE
          )
          lims <- c(CI_1[1, 2], CI_1[3, 2])
        }
        if (isTRUE(lims[1L] > lims[2L])) {
          .dmar_refuse(c(
            "ss_aipe_R2(): at N = ", N, " the lower confidence limit for the ",
            "expected sample R2 is above the upper limit, so no width can be ",
            "computed there; this is an internal error."
          ), "internal_error")
        }
        lims
      }
      if (simulate) {
        if (!is.null(seed)) .dmar_local_seed(seed)
        minimum <- p + 2
        # The width at the expected sample R-squared gives a starting value.
        # Only the simulations determine whether a candidate meets the target.
        seed_width_met <- function(N) {
          expected <- Expected_R2(true_R2 = true_R2, N = N, p = p)
          limits <- if (random_predictors) {
            random_limits_at(expected, N)
          } else {
            .ci_R2_fixed_limits_fast(
              expected, N, p, alpha_lower, alpha_upper,
              tol = tol
            )
          }
          span <- limits[2L] - limits[1L]
          isTRUE(span > 0 && span - width <= tol)
        }
        start <- .R2_simulation_width_start(minimum, seed_width_met)
        meets_target <- function(N, replications) {
          simulation <- ss_aipe_R2_sensitivity(
            specified_N = N, true_R2 = true_R2, p = p, width = width,
            conf_level = conf_level, random_predictors = random_predictors,
            generate_random_predictors = random_predictors, G = replications,
            progress = FALSE
          )
          term <- if (is.null(assurance)) {
            "mean_ci_width"
          } else {
            "pct_ci_less_width"
          }
          estimate <- simulation[["value"]][simulation[["term"]] == term]
          if (!is.finite(estimate)) {
            .dmar_refuse(
              c(
                "No finite interval was available to estimate the simulation ",
                "target at N = ", N, " in ", replications, " replications."
              ), "computation_failed",
              reason = "no_finite_intervals",
              N = N, G = replications
            )
          }
          if (is.null(assurance)) estimate <= width else estimate >= assurance
        }
        coarse_N <- .R2_simulated_width_search(
          start, minimum, G_initial, meets_target
        )
        size <- .R2_simulated_width_search(
          coarse_N, minimum, G, meets_target
        )
        return(plan_table(data.frame(term = "necessary_N", value = size)))
      }
      N_0 <- p + 1 + p
      Continue <- TRUE
      while (Continue == TRUE) {
        CI_0 <- ci_R2(
          R2 = Expected_R2(
            true_R2 = true_R2,
            N = N_0, p = p
          ), conf_level = NULL, alpha_lower = alpha_lower,
          alpha_upper = alpha_upper, N = N_0, p = p, random_predictors = FALSE
        )
        Continue <- sum(is.na(CI_0[["value"]])) > 0
        N_0 <- N_0 + 1
      }
      if (which_width == "Full") {
        N_1 <- N_0 + 1
        # Inner-loop fast path: skip ci_R2's data.frame wrapping; the
        # fixed-predictors helper returns just c(lower, upper).
        R2_hat <- Expected_R2(
          true_R2 = true_R2,
          N = N_1, p = p
        )
        lims <- .ci_R2_fixed_limits_fast(R2_hat, N_1, p, alpha_lower,
          alpha_upper,
          tol = tol
        )
        w_F <- lims[2L] - lims[1L]
        Diff <- w_F - width
        while (Diff > tol || is.na(Diff)) {
          N_1 <- N_1 + 1
          R2_hat <- Expected_R2(
            true_R2 = true_R2,
            N = N_1, p = p
          )
          lims <- .ci_R2_fixed_limits_fast(R2_hat, N_1, p, alpha_lower,
            alpha_upper,
            tol = tol
          )
          w_F <- lims[2L] - lims[1L]
          Diff <- w_F - width
        }
        if (random_predictors == TRUE) {
          # The search for random predictors starts from the fixed-predictor
          # plan.
          R2_hat <- Expected_R2(
            true_R2 = true_R2,
            N = N_1, p = p
          )
          lims <- random_limits_at(R2_hat, N_1)
          w_F <- lims[2L] - lims[1L]
          Diff <- w_F - width
          while (Diff > tol || is.na(Diff)) {
            N_1 <- N_1 + 1
            R2_hat <- Expected_R2(
              true_R2 = true_R2,
              N = N_1, p = p
            )
            lims <- random_limits_at(R2_hat, N_1)
            w_F <- lims[2L] - lims[1L]
            Diff <- w_F - width
          }
        }
        Result_Full <- data.frame(term = "necessary_N", value = N_1)
        if (is.null(assurance) == TRUE) {
          attr(Result_Full, "analysis_notes") <- paste0(
            "For this analytical plan, check the mean full interval width ",
            "by simulation at the proposed N. See ?ss_aipe_R2."
          )
          return(plan_table(Result_Full))
        }
        if (!is.null(assurance)) {
          certainty_limit_lower <- ci_R2(
            R2 = Expected_R2(
              true_R2 = true_R2,
              N = N_1, p = p
            ), alpha_lower = 1 - assurance,
            alpha_upper = 0, N = N_1, p = p, random_predictors =
              random_predictors
          )[1, 2]
          certainty_limit_upper <- ci_R2(R2 = Expected_R2(
            true_R2 = true_R2,
            N = N_1, p = p
          ), alpha_lower = 0, alpha_upper = 1 -
            assurance, N = N_1, p = p, random_predictors = random_predictors)[
            3,
            2
          ]
          N_2 <- N_1
          CI_2 <- ci_R2(
            R2 = certainty_limit_upper,
            alpha_lower = alpha_lower, alpha_upper = alpha_upper,
            N = N_2, p = p, random_predictors = random_predictors
          )
          w_F <- CI_2[3, 2] - CI_2[1, 2]
          Diff <- w_F - width
          while (Diff > tol || is.na(Diff)) {
            N_2 <- N_2 + 1
            certainty_limit_upper_i <- ci_R2(R2 = Expected_R2(
              true_R2 = true_R2,
              N = N_2, p = p
            ), alpha_lower = 0, alpha_upper = 1 -
              assurance, N = N_2, p = p, random_predictors = random_predictors)[
              3, 2
            ]
            CI_2 <- ci_R2(
              R2 = certainty_limit_upper_i,
              alpha_lower = alpha_lower, alpha_upper = alpha_upper,
              N = N_2, p = p, random_predictors = random_predictors
            )
            w_F <- CI_2[3, 2] - CI_2[1, 2]
            Diff <- w_F - width
          }
          N_Upper_Conf_Lim <- N_2
          N_3 <- N_1
          CI_3 <- ci_R2(
            R2 = certainty_limit_lower,
            alpha_lower = alpha_lower, alpha_upper = alpha_upper,
            N = N_3, p = p, random_predictors = random_predictors
          )
          w_F <- CI_3[3, 2] - CI_3[1, 2]
          Diff <- w_F - width
          while (Diff > tol || is.na(Diff)) {
            N_3 <- N_3 + 1
            certainty_limit_lower_i <- ci_R2(
              R2 = Expected_R2(
                true_R2 = true_R2,
                N = N_3, p = p
              ), alpha_lower = 1 - assurance,
              alpha_upper = 0, N = N_3, p = p, random_predictors =
                random_predictors
            )[1, 2]
            CI_3 <- ci_R2(
              R2 = certainty_limit_lower_i,
              alpha_lower = alpha_lower, alpha_upper = alpha_upper,
              N = N_3, p = p, random_predictors = random_predictors
            )
            w_F <- CI_3[3, 2] - CI_3[1, 2]
            Diff <- w_F - width
          }
          N_Lower_Conf_Lim <- N_3
          if (N_Upper_Conf_Lim >= N_Lower_Conf_Lim) {
            Result_Full <- data.frame(
              term = "necessary_N",
              value = N_Upper_Conf_Lim
            )
          }
          if (N_Lower_Conf_Lim > N_Upper_Conf_Lim) {
            Result_Full <- data.frame(
              term = "necessary_N",
              value = N_Lower_Conf_Lim
            )
          }
          CI_WIDTH_R2 <- function(R2, conf_level, N, p, random_predictors) {
            Lims <- ci_R2(
              R2 = Expected_R2(
                true_R2 = R2,
                N, p
              ), conf_level = conf_level, N = N, p = p,
              random_predictors = random_predictors
            )
            Lims[3, 2] - Lims[1, 2]
          }
          Pop_Values <- find_population_R2(
            E_R2_low = certainty_limit_lower,
            E_R2_up = certainty_limit_upper,
            N = N_1, p = p
          )
          optimize_result <- optimize(
            f = CI_WIDTH_R2,
            interval = c(
              max(Pop_Values[1]*0.98, 1e-06), min(Pop_Values[2]*1.02, 0.999999)
            ),
            maximum = TRUE, tol = .Machine[["double.eps"]]^0.5,
            N = N_1, p = p, conf_level = conf_level, random_predictors =
              random_predictors
          )[["maximum"]]
          optimize_result <- Expected_R2(
            true_R2 = optimize_result,
            N_1, p
          )
          N_Op <- NULL
          N_Op_Up <- NULL
          N_Op_Low <- NULL
          if ((round(certainty_limit_lower, 4) <
                 round(optimize_result, 4)) && (round(
            optimize_result,
            4
          ) < round(
            certainty_limit_upper,
            4
          ))) {
            if (random_predictors == TRUE) {
              certainty_limit_lower <- ci_R2(
                R2 = optimize_result,
                alpha_lower = 1 - assurance, alpha_upper = 0,
                N = N_1, p = p, random_predictors = random_predictors
              )[1, 2]
              certainty_limit_upper <- ci_R2(
                R2 = optimize_result,
                alpha_lower = 0, alpha_upper = 1 - assurance,
                N = N_1, p = p, random_predictors = random_predictors
              )[3, 2]
              if (certainty_limit_lower > optimize_result) {
                certainty_limit_lower <- optimize_result
              }
              N_Op_Low <- N_1
              CI_Op_Low <- ci_R2(
                R2 = certainty_limit_lower,
                alpha_lower = alpha_lower, alpha_upper = alpha_upper,
                N = N_Op_Low, p = p, random_predictors = random_predictors
              )
              w_F <- CI_Op_Low[3, 2] - CI_Op_Low[1, 2]
              Diff <- w_F - width
              while (Diff > tol || is.na(Diff)) {
                N_Op_Low <- N_Op_Low + 1
                CI_Op_Low <- ci_R2(
                  R2 = certainty_limit_lower,
                  alpha_lower = alpha_lower, alpha_upper = alpha_upper,
                  N = N_Op_Low, p = p, random_predictors = random_predictors
                )
                w_F <- CI_Op_Low[3, 2] - CI_Op_Low[1, 2]
                Diff <- w_F - width
              }
              if (certainty_limit_upper < optimize_result) {
                certainty_limit_upper <- optimize_result
              }
              N_Op_Up <- N_1
              CI_Op_Up <- ci_R2(
                R2 = certainty_limit_upper,
                alpha_lower = alpha_lower, alpha_upper = alpha_upper,
                N = N_Op_Up, p = p, random_predictors = random_predictors
              )
              w_F <- CI_Op_Up[3, 2] - CI_Op_Up[1, 2]
              Diff <- w_F - width
              while (Diff > tol || is.na(Diff)) {
                N_Op_Up <- N_Op_Up + 1
                CI_Op_Up <- ci_R2(
                  R2 = certainty_limit_upper,
                  alpha_lower = alpha_lower, alpha_upper = alpha_upper,
                  N = N_Op_Up, p = p, random_predictors = random_predictors
                )
                w_F <- CI_Op_Up[3, 2] - CI_Op_Up[1, 2]
                Diff <- w_F - width
              }
              # If the original limits and the optimized lower limit accept the
              # starting N, check the interior width too. The upper limit and
              # the interior contribute separate candidates to the maximum.
              if (N_1 == N_Lower_Conf_Lim && N_1 == N_Upper_Conf_Lim &&
                    N_1 == N_Op_Low) {
                N_Op <- N_1
                CI_Op <- ci_R2(
                  R2 = optimize_result, alpha_lower = alpha_lower,
                  alpha_upper = alpha_upper, N = N_Op, p = p,
                  random_predictors = random_predictors
                )
                w_F <- CI_Op[3, 2] - CI_Op[1, 2]
                Diff <- w_F - width
                while (Diff > tol || is.na(Diff)) {
                  N_Op <- N_Op + 1
                  CI_Op <- ci_R2(
                    R2 = optimize_result, alpha_lower = alpha_lower,
                    alpha_upper = alpha_upper, N = N_Op,
                    p = p, random_predictors = random_predictors
                  )
                  w_F <- CI_Op[3, 2] - CI_Op[1, 2]
                  Diff <- w_F - width
                }
              }
              Necessary_N <- max(N_1, N_Lower_Conf_Lim, N_Upper_Conf_Lim,
                N_Op_Low, N_Op_Up, N_Op,
                na.rm = TRUE
              )
              ci_R2(
                R2 = Expected_R2(
                  true_R2 = true_R2,
                  N = Necessary_N, p = p
                ), alpha_lower = alpha_lower,
                alpha_upper = alpha_upper, N = Necessary_N,
                p = p, random_predictors = random_predictors
              )
              Result_Full <- data.frame(
                term = "necessary_N",
                value = Necessary_N
              )
            }
            if (random_predictors == FALSE) {
              Prob_F_Max_Width <- pf(q = convert_R2_f(
                R2 = optimize_result,
                p = p, N = N_1
              )[1, 2], df1 = p, df2 = N_1 - p -
                1, ncp = convert_R2_lambda(
                R2 = true_R2,
                N = N_1
              )[1, 2])
              low_lim_F <- qf(
                p = max(0, (Prob_F_Max_Width - (1 - assurance)/2)), df1 = p,
                df2 = N_1 - p - 1,
                ncp = convert_R2_lambda(R2 = true_R2, N = N_1)[1, 2]
              )
              up_lim_F <- qf(
                p = min((Prob_F_Max_Width +
                           (1 - assurance)/2), 1), df1 = p,
                df2 = N_1 - p - 1, ncp = convert_R2_lambda(
                  R2 = true_R2,
                  N = N_1
                )[1, 2]
              )
              low_R2 <- convert_f_R2(
                F_value = low_lim_F, df_1 = p,
                df_2 = N_1 - p - 1
              )[1, 2]
              up_R2 <- convert_f_R2(
                F_value = up_lim_F, df_1 = p,
                df_2 = N_1 - p - 1
              )[1, 2]
              n_1 <- N_1 - 1
              if (up_R2 > 0 && up_R2 < 1) {
                N_4 <- n_1 + 1
                CI_4 <- ci_R2(
                  R2 = Expected_R2(
                    true_R2 = up_R2,
                    N = N_4, p = p
                  ), alpha_lower = alpha_lower,
                  alpha_upper = alpha_upper, N = N_4, p = p,
                  random_predictors = random_predictors
                )
                w_F <- CI_4[3, 2] - CI_4[1, 2]
                Diff <- w_F - width
                while (Diff > tol || is.na(Diff)) {
                  N_4 <- N_4 + 1
                  CI_4 <- ci_R2(
                    R2 = Expected_R2(
                      true_R2 = up_R2,
                      N = N_4, p = p
                    ), alpha_lower = alpha_lower,
                    alpha_upper = alpha_upper, N = N_4, p = p,
                    random_predictors = random_predictors
                  )
                  w_F <- CI_4[3, 2] - CI_4[1, 2]
                  Diff <- w_F - width
                }
                n_up_R2 <- N_4
              }
              if (low_R2 > 0 && low_R2 < 1) {
                N_5 <- n_1 + 1
                CI_5 <- ci_R2(
                  R2 = Expected_R2(
                    true_R2 = low_R2,
                    N = N_5, p = p
                  ), alpha_lower = alpha_lower,
                  alpha_upper = alpha_upper, N = N_5, p = p,
                  random_predictors = random_predictors
                )
                w_F <- CI_5[3, 2] - CI_5[1, 2]
                Diff <- w_F - width
                while (Diff > tol || is.na(Diff)) {
                  N_5 <- N_5 + 1
                  CI_5 <- ci_R2(
                    R2 = Expected_R2(
                      true_R2 = low_R2,
                      N = N_5, p = p
                    ), alpha_lower = alpha_lower,
                    alpha_upper = alpha_upper, N = N_5, p = p,
                    random_predictors = random_predictors
                  )
                  w_F <- CI_5[3, 2] - CI_5[1, 2]
                  Diff <- w_F - width
                }
                n_low_R2 <- N_5
              }
              if (low_R2 == 0 || low_R2 == 1) {
                n_low_R2 <- N_1
              }
              if (up_R2 == 0 || up_R2 == 1) {
                n_up_R2 <- N_1
              }
              if ((n_low_R2 >= n_up_R2) && (n_low_R2 > Result_Full[1, 2])) {
                Result_Full <- data.frame(
                  term = "necessary_N", value =
                    n_low_R2
                )
              }
              if ((n_up_R2 > n_low_R2) && (n_up_R2 > Result_Full[1, 2])) {
                Result_Full <- data.frame(term = "necessary_N", value = n_up_R2)
              }
            }
          }
          attr(Result_Full, "analysis_notes") <- paste0(
            "For this analytical assurance plan, simulate at the proposed ",
            "N to estimate the proportion of all studies that yield an ",
            "interval no wider than the target. See ?ss_aipe_R2."
          )
          return(plan_table(Result_Full))
        }
      }


      if (which_width != "Full") {
        # The plan for a half-width: the smallest N, of those from N_0 + 1,
        # such that the distance from the expected sample R2 to the limit is no
        # larger than width at that N and at every larger one. The distance to
        # the upper limit can rise with N before it falls, so the first N at
        # which it is within width can lie below sample sizes at which it is
        # not; .R2_half_width_search_N() (R/R2_internals.R) finds the largest
        # N that misses and returns the next one. The limits are those of
        # ci_R2() for the kind of predictors asked for, from the helpers that
        # skip its data frame.
        distances_at_N <- function(N) {
          R2_hat <- Expected_R2(true_R2 = true_R2, N = N, p = p)
          if (random_predictors == TRUE) {
            lims <- random_limits_at(R2_hat, N)
          } else {
            lims <- .ci_R2_fixed_limits_fast(R2_hat, N, p, alpha_lower,
              alpha_upper,
              tol = tol
            )
          }
          w_L <- R2_hat - lims[1L]
          w_U <- lims[2L] - R2_hat
          c(
            if (which_width == "Lower") w_L else w_U,
            max(w_L, w_U, lims[2L] - lims[1L])
          )
        }
        N_1 <- .R2_half_width_search_N(distances_at_N,
          N_min = N_0 + 1,
          width = width, tol = tol
        )
        Result_Half <- data.frame(term = "necessary_N", value = N_1)
        return(plan_table(Result_Half))
      }
    },
    warning = function(w) {
      if (inherits(w, "dmar_nc_F_clamp")) invokeRestart("muffleWarning")
    }
  )
}

# Find adjacent sample sizes on opposite sides of the simulated criterion.
# Each N is evaluated once per stage, so a repeated draw cannot reverse the
# classification of a bracket endpoint during bisection.
.R2_simulated_width_search <- function(start, minimum, G, meets_target) {
  current <- max(start, minimum)
  passes <- meets_target(current, G)
  step <- 1
  for (i in seq_len(10L)) {
    if (passes && current == minimum) return(current)
    candidate <- if (passes) {
      max(minimum, current - step)
    } else {
      min(.Machine[["integer.max"]], current + step)
    }
    if (candidate == current) break()
    candidate_passes <- meets_target(candidate, G)
    if (candidate_passes != passes) {
      low <- min(current, candidate)
      high <- max(current, candidate)
      while (high - low > 1) {
        middle <- low + floor((high - low)/2)
        if (meets_target(middle, G)) high <- middle else low <- middle
      }
      return(high)
    }
    current <- candidate
    step <- max(2*step, floor(start/32))
  }
  if (passes && current == minimum) return(current)
  .dmar_refuse(
    c(
      "The simulation search found no adjacent sample sizes bracketing the ",
      "target from N = ", start, " through N = ", current, " with G = ", G,
      " replications per size."
    ), "computation_failed",
    reason = "search_limit", start_N = start,
    last_N = current, G = G
  )
}

# Locate a starting sample size for simulation using the expected sample
# R-squared. The numerical limit also bounds the R-squared half-width planner.
.R2_simulation_width_start <- function(minimum, width_met, maximum = 1e7) {
  low <- high <- minimum
  while (high <= maximum) {
    if (width_met(high)) {
      while (high - low > 1) {
        middle <- low + floor((high - low)/2)
        if (width_met(middle)) high <- middle else low <- middle
      }
      return(high)
    }
    if (high == maximum) break()
    low <- high
    high <- min(maximum, 2*high)
  }
  .dmar_refuse(c(
    "The analytical starting width for simulation could not be reached ",
    "at any sampled size through N = ", maximum, "."
  ), "computation_failed", reason = "starting_width_limit", max_N = maximum)
}
