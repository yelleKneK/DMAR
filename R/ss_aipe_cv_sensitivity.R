#' Sensitivity Analysis for Sample Size Planning From the Accuracy in Parameter
#' Estimation Perspective for the Coefficient of Variation
#'
#' @description
#' Simulates a sample size plan for the coefficient of variation to show
#' what it delivers when the population value differs from the planning
#' value, or at a sample size chosen in advance. It takes the population
#' coefficient of variation, either a planning value or a sample size, and
#' a target width, and returns summaries of the estimate, the interval
#' width, the proportion of intervals no wider than the target, and
#' coverage over \code{G} simulated normal samples (Kelley, 2007; Maxwell,
#' Delaney, & Kelley, 2027, Section 3.11 on power-based sample size
#' planning).
#'
#' @param true_cv Population coefficient of variation (the data generating
#'   value); a single positive number
#' @param supposed_cv The supposed coefficient of variation, the planning value
#'   from which
#'   \code{\link{ss_aipe_cv}} plans the study (a value the researcher supposes,
#'   not an estimate
#'   computed from data); must be positive. Supply this or \code{specified_N}
#'   but not both.
#' @param width Desired (full) width of the two-sided confidence interval for
#'   the population coefficient
#'   of variation; a single positive number. With \code{specified_N} it may be
#'   left \code{NULL}, and
#'   \code{pct_ci_less_width} is then \code{NaN}.
#' @param assurance Probability with which the realized interval should be no
#'   wider than \code{width},
#'   passed to \code{\link{ss_aipe_cv}}: \code{NULL} (plan for the expected
#'   width) or a single number
#'   strictly between 0 and 1; see \code{\link{ss_aipe_cv}} for how the
#'   procedure behaves near .50.
#'   With \code{specified_N} it is only echoed.
#' @param assurance_method Planning procedure passed to
#'   \code{\link{ss_aipe_cv}}.
#'   With \code{"exact"}, the simulation record also reports
#'   \code{unconditional_width_probability}, counting every generated sample
#'   in the denominator. With a specified N, this evaluates that size directly.
#' @param true_mean Population mean used by the simulator to generate data, a
#'   single positive number
#'   (the standard deviation is determined by \code{true_mean} and
#'   \code{true_cv}, since
#'   CV = sigma/mu). Default 100.
#' @param specified_N Pre-specified sample size to evaluate, a whole number of
#'   at least 4 (use this
#'   when you want the sensitivity results at a fixed \emph{N} rather than at
#'   the \emph{N} that
#'   \code{\link{ss_aipe_cv}} would recommend); incompatible with
#'   \code{supposed_cv}.
#' @param conf_level Nominal confidence level; default 0.95.
#'   A numeric level must be greater than 0 and less than 1.
#' @param G The number of data sets generated for the run. The default is
#'   1000. Increase (e.g., 5000 or 10000) for stable Type I error estimates.
#' @param progress Logical. If \code{TRUE} the simulation prints the iteration
#'   index after each
#'   replication (helpful for long runs); default \code{FALSE}.
#' @param filename An optional path for a comma separated file recording every
#'   replication (the two
#'   confidence limits, the realized coefficient of variation, a coverage
#'   indicator, and the interval
#'   width): nothing is written when \code{filename} is \code{NULL} (the
#'   default), a new file with a
#'   header row is created otherwise, an existing file at that path is appended
#'   to, and a throwaway
#'   run should point it at \code{tempfile(fileext = ".csv")}.
#' @inheritParams ss_aipe_R2_sensitivity seed
#'
#' @details
#' Sample size planning for the coefficient of variation under the Accuracy in
#' Parameter Estimation
#' framework chooses \emph{N} so that the expected (or, with assurance, the
#' high-probability) confidence
#' interval width is no larger than \code{width} (Kelley, 2007). Because the
#' procedure assumes the
#' planning value \code{supposed_cv} matches the population value
#' \code{true_cv}, in practice
#' the realized width will deviate from the planned width whenever the planning
#' value is wrong. This
#' sensitivity analysis quantifies the deviation by Monte Carlo simulation: the
#' planned \emph{N} is
#' obtained from \code{\link{ss_aipe_cv}} with \code{supposed_cv}, then samples
#' are drawn from the
#' \emph{true} population (with coefficient of variation \code{true_cv}) and the
#' realized confidence
#' interval widths are summarized.
#'
#' For planning a sample size so that a confidence interval is sufficiently
#' narrow, see Maxwell, Delaney,
#' & Kelley (2027, Section 3.9.1.5, and Section 4.9 on assurance).
#'
#' The samples are drawn from a normal population, which the interval and the
#' plan assume, so the
#' function does not show what a plan delivers for a population that is not
#' normal. With a skewed
#' population the coverage of the interval departs from the stated level: in
#' 40,000 samples at each of
#' the three plans for a coefficient of variation of .50, a width of .20, and 95
#' percent confidence (79
#' without \code{assurance}, 97 with an assurance of .80, and 142 with .99),
#' coverage was .97 for a gamma
#' population with that coefficient of variation, and for a lognormal one it was
#' .915, .913, and .905,
#' lowest at the largest plan. The proportion of intervals no wider than
#' \code{width} was .55, .88, and
#' 1.00 for the gamma population and .59, .84, and .99 for the lognormal one.
#' For a normal population
#' that probability, computed from the noncentral \emph{t} distribution, is .53,
#' .84, and 1.00 (see
#' \code{\link{ss_aipe_cv}} and \code{\link{ci_cv}}).
#'
#' @return
#' A \code{data.frame} with columns \code{term} and \code{value}
#' summarizing the Monte Carlo results across the \code{G} replications.
#' The \code{term} entries are: \code{"mean_cv"}, \code{"median_cv"},
#' \code{"sd_cv"} (mean / median / SD of the observed sample
#' coefficients of variation); \code{"mean_ci_width"},
#' \code{"median_ci_width"}, \code{"sd_ci_width"} (corresponding
#' summaries of the realized interval widths); \code{"pct_ci_less_width"}
#' (proportion of intervals at or below the planning width \code{width});
#' \code{"pct_ci_miss_low"} and \code{"pct_ci_miss_high"} (tail-specific
#' non-coverage); \code{"total_type_I_error"} (overall empirical
#' non-coverage of \code{true_cv}); plus the input echoes
#' \code{"total_N"} (the sample size evaluated), \code{"true_cv"},
#' \code{"supposed_cv"} (NA when \code{specified_N} was supplied
#' instead), \code{"width"}, \code{"conf_level"}, and
#' \code{"assurance"} (present only when an assurance was supplied). The
#' proportion rows are on the 0 to 1 scale, not percentages, so
#' \code{total_type_I_error} is the sum of \code{pct_ci_miss_low} and
#' \code{pct_ci_miss_high}. An endpoint equal to the population
#' coefficient of variation counts as covered, as in the saved replication
#' record.
#'
#' \strong{Which replications each row describes.} Three rules decide it.
#' \enumerate{
#'   \item A replication whose sample mean is not positive has no
#'     confidence interval for the coefficient of variation
#'     (\code{\link{ci_cv}} requires a positive mean), and its sample
#'     coefficient is negative or undefined; this can happen when
#'     \code{true_cv} is large and the sample is small. All ten statistic
#'     rows, \code{mean_cv}, \code{median_cv}, and \code{sd_cv} included,
#'     describe the replications with a positive mean, so that every row
#'     is about the same samples. Such a replication is recorded with its
#'     coefficient and missing limits in the file \code{filename} names.
#'     One warning of class \code{dmar_replications_without_interval}
#'     states how many there were, and the count is
#'     \code{attr(, "simulation")$failed}.
#'   \item An interval can have an infinite upper limit (see
#'     \code{\link{ci_cv}}). Such an interval has infinite width and
#'     counts as not meeting the width target in \code{pct_ci_less_width}.
#'     \code{mean_ci_width} and \code{sd_ci_width} are over the finite
#'     widths, since one infinite width would make both uninformative, and
#'     \code{median_ci_width} is over all widths, infinite ones included.
#'     The number of infinite widths is
#'     \code{attr(, "simulation")$n_infinite_width}.
#'   \item An interval with an infinite upper limit is a valid interval
#'     of \code{\link{ci_cv}}, which signals nothing for it. One warning
#'     of class \code{dmar_replications_with_infinite_limit} states how
#'     many replications had one and how they enter the rows; the
#'     condition carries the count as \code{n_replications} and the
#'     number of replications as \code{G}.
#' }
#' The attribute \code{simulation} (see the section on the record of the
#' simulation) has one element more here, \code{n_infinite_width}.
#'
#' @template fitted_table_value
#' @section The record of the simulation:
#' Every sensitivity function of the package summarizes its replications
#' over one denominator: the replications that produced a confidence
#' interval (for a power sensitivity function, a test). The proportion of
#' intervals that met the width target (\code{pct_ci_less_width}), the
#' proportions of intervals that missed the true value, and the summaries
#' of the widths are all taken over those replications. A replication
#' without an interval is in none of these rows. It is counted, and the
#' returned table carries the counts in its attribute \code{simulation},
#' a list read with \code{attr(x, "simulation")}:
#' \describe{
#'   \item{\code{attempted}}{the number of replications asked for
#'     (\code{G}).}
#'   \item{\code{returned}}{the number that produced an interval (a
#'     test).}
#'   \item{\code{failed}}{the number that did not
#'     (\code{attempted - returned}).}
#'   \item{\code{denominator}}{the number of replications the rows named
#'     above are taken over, which is \code{returned}.}
#'   \item{\code{width_target_probability}}{the proportion of the
#'     replications with an interval whose interval met the width target,
#'     the value of the \code{pct_ci_less_width} row; \code{NA} for a
#'     function or a call without a width target, and when no replication
#'     produced an interval.}
#'   \item{\code{width_target_mc_ci}}{the exact binomial
#'     (Clopper--Pearson) limits for that proportion, at the confidence
#'     level of the table. They describe the error of the simulation, which
#'     shrinks as \code{G} grows, and nothing else.}
#' }
#' A function that records more about its run adds elements to the list,
#' and its help page names them. The line "Replications" beneath the
#' printed table gives \code{G}, and the three counts when a replication
#' was without an interval. With many replications without an interval the
#' rows describe only the studies in which the interval could be formed,
#' so \code{failed} is to be reported beside them.
#'
#' @references
#' Chattopadhyay, B., & Kelley, K. (2016). Estimation of the coefficient of
#' variation with minimum
#' risk: A sequential method for minimizing sampling error and study cost.
#' \emph{Multivariate
#' Behavioral Research, 51}(5), 627--648. \doi{10.1080/00273171.2016.1203279}
#'
#' Kelley, K. (2007). Sample size planning for the coefficient of variation from
#' the accuracy in
#' parameter estimation approach. \emph{Behavior Research Methods, 39}(4),
#' 755--766.
#'   \doi{10.3758/BF03192966}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge. (See Chapter 3 on confidence intervals for
#'   effect sizes.)
#'
#' @examples
#' # Textbook scenario (Kelley, 2007). A researcher plans a study to estimate
#' # the
#' # coefficient of variation of reaction times with a 95% confidence interval
#' # no
#' # wider than .10. They guess from prior work that the population coefficient
#' # of
#' # variation is around .25 and apply ss_aipe_cv() to obtain a planned N.
#'
#' # Question 1: how does the realized interval width behave when the planning
#' # value is correct (well-specified case)? G = 100 keeps the example quick;
#' # a reported sensitivity analysis deserves the default G = 1000 or more.
#' set.seed(113)
#' ss_aipe_cv_sensitivity(
#'   true_cv = 0.25,
#'   supposed_cv = 0.25,
#'   width = 0.10,
#'   assurance = NULL,
#'   conf_level = 0.95,
#'   G = 100,
#'   progress = FALSE
#' )
#'
#' # Question 2: what happens if the planning value is materially smaller than
#' # the true coefficient of variation (a common direction of misspecification,
#' # since planning values are often optimistic)? The intervals will be wider on
#' # average than the target and the pct_ci_less_width will fall.
#' set.seed(113)
#' ss_aipe_cv_sensitivity(
#'   true_cv = 0.35,
#'   supposed_cv = 0.25,
#'   width = 0.10,
#'   assurance = NULL,
#'   conf_level = 0.95,
#'   G = 100,
#'   progress = FALSE
#' )
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{ss_aipe_cv}}, \code{\link{ci_cv}}, \code{\link{cv}}
#'
#' @keywords design htest
#'
#' @seealso \code{\link{design_consequences}} for what a chosen design delivers:
#'   power, the Type S (sign) and Type M (exaggeration) errors of the
#'   significance filter, and the expected confidence interval width.
#'
#' @family AIPE sample size planning
#'
#' @export
ss_aipe_cv_sensitivity <- function(
  true_cv = NULL, supposed_cv = NULL,
  width = NULL, assurance = NULL, true_mean = 100,
  specified_N = NULL, conf_level = 0.95,
  G = 1000L, progress = FALSE,
  filename = NULL, seed = NULL, assurance_method = c("kelley_2007", "exact")
) {
  assurance_method <- match.arg(assurance_method)
  .dmar_check_flag(progress, "progress")
  .dmar_check_conf_level(conf_level)
  .dmar_check_numbers("ss_aipe_cv_sensitivity", c(
    "true_cv", "supposed_cv",
    "true_mean"
  ))
  .dmar_check_assurance(assurance)
  if (is.null(supposed_cv) && is.null(specified_N)) {
    .dmar_refuse_argument(
      "You must specify either 'supposed_cv' or 'specified_N'.",
      arg = c("supposed_cv", "specified_N")
    )
  }
  if (!is.null(supposed_cv) && !is.null(specified_N)) {
    .dmar_refuse_argument(
      "You must specify 'supposed_cv' or 'specified_N', but not both.",
      arg = c("supposed_cv", "specified_N")
    )
  }
  .check_filename(filename)
  G <- .dmar_check_count(G, "G")

  # One number each, finite and positive: the two coefficients of
  # variation, the mean the scores are generated with (a mean that is not
  # positive gives a negative standard deviation or no coefficient, and a
  # vector would generate a mixture), and the width.
  positive_number <- function(x) {
    is.numeric(x) && length(x) == 1L &&
      is.finite(x) && x > 0
  }
  if (!positive_number(true_cv)) {
    .dmar_refuse_argument(c(
      "'true_cv' must be a single finite positive number, the population ",
      "coefficient of variation the samples are generated with; ",
      .dmar_given(true_cv), "."
    ), arg = "true_cv", value = true_cv)
  }
  if (!is.null(supposed_cv) && !positive_number(supposed_cv)) {
    .dmar_refuse_argument(
      c(
        "'supposed_cv' must be a single finite positive number, the ",
        "coefficient of variation the study is planned with (see ",
        "Chattopadhyay & Kelley, 2016); ", .dmar_given(supposed_cv), "."
      ),
      arg = "supposed_cv", value = supposed_cv
    )
  }
  if (!positive_number(true_mean)) {
    .dmar_refuse_argument(c(
      "'true_mean' must be a single finite positive number, the population ",
      "mean the samples are generated with; ", .dmar_given(true_mean),
      ". The coefficient of variation is that of a population with a ",
      "positive mean."
    ), arg = "true_mean", value = true_mean)
  }
  if (!is.null(width) && !positive_number(width)) {
    .dmar_refuse_argument(c(
      "'width' must be NULL or a single finite positive number, the ",
      "desired full width of the confidence interval; ", .dmar_given(width),
      "."
    ), arg = "width", value = width)
  }

  if (!is.null(supposed_cv)) {
    N <- ss_aipe_cv(
      true_cv = supposed_cv, true_mean = NULL, true_sd = NULL,
      width = width, conf_level = conf_level, alpha_lower = NULL,
      alpha_upper = NULL, assurance = assurance, assurance_method =
        assurance_method
    )[1, 2]
  } else {
    N <- .dmar_check_count(
      specified_N, "specified_N",
      min = 4L,
      reason = base::paste0(
        "It is the sample size of each simulated study, and 4 is the ",
        "smallest size ss_aipe_cv() plans."
      )
    )
  }

  .dmar_local_seed(seed)

  # A replication whose sample mean is not positive has no interval: ci_cv()
  # refuses it. Such replications are counted here, left out of the width
  # and coverage summaries, and reported once after the sweep.
  n_without_interval <- 0L

  CN <- c("ci_lower", "ci_upper", "cv", "int_ok", "Width")
  Results <- matrix(NA, G, length(CN))
  colnames(Results) <- CN

  for (i in seq_len(G)) {
    if (progress == TRUE) message(i)
    X <- rnorm(N, mean = true_mean, sd = true_cv*true_mean)
    if (base::mean(X) <= 0) {
      n_without_interval <- n_without_interval + 1L
      Results[i, 3] <- stats::sd(X)/base::mean(X)
      next
    }
    CI_for_CV <- ci_cv(data = X, conf_level = conf_level)

    Results[i, 1] <- CI_for_CV[["value"]][CI_for_CV[["term"]] == "ci_lower"]
    Results[i, 2] <- CI_for_CV[["value"]][CI_for_CV[["term"]] == "ci_upper"]
    Results[i, 3] <- CI_for_CV[["value"]][CI_for_CV[["term"]] == "cv"]

    Results[i, 4] <- sum((Results[i, 1] <= true_cv) & (true_cv <= Results[
      i,
      2
    ]))
    Results[i, 5] <- Results[i, 2] - Results[i, 1]
  }

  if (n_without_interval > 0L) {
    .dmar_warn(
      sprintf(
        base::paste0(
          "The sample mean was not positive in %d of the %d ",
          "replications, where no interval for the coefficient of ",
          "variation exists; those replications are left out of every ",
          "summary row."
        ),
        n_without_interval, G
      ), "replications_without_interval",
      n_without_interval = n_without_interval, G = G
    )
  }

  Results <- as.data.frame(Results)

  if (!is.null(filename)) {
    if (file.exists(filename) && file.size(filename) > 0) {
      message(
        "The file '", filename,
        "' already exists; the simulation results are appended to it."
      )
      utils::write.table(Results, filename,
        sep = ",", row.names = FALSE,
        col.names = FALSE, append = TRUE
      )
    } else {
      utils::write.table(Results, filename,
        sep = ",", row.names = FALSE,
        append = FALSE
      )
    }
  }

  # Every summary row is over the replications that have an interval, those
  # with a positive sample mean. An infinite upper limit gives an infinite
  # width: it does not meet the width target, stays in the median of the
  # widths, and is left out of their mean and standard deviation.
  has_interval <- !is.na(Results[, 1])
  Lower <- Results[has_interval, 1]
  Upper <- Results[has_interval, 2]
  Obs_CV <- Results[has_interval, 3]
  Width_all <- Upper - Lower
  Width_finite <- Width_all[is.finite(Width_all)]
  # Without a width target (`width` may be NULL with specified_N) the
  # proportion row is NaN and the record has no width entries.
  met_width <- NULL
  if (!is.null(width)) {
    met_width <- rep(FALSE, G)
    met_width[has_interval] <- Width_all <= width
  }

  missed <- rep(NA_real_, 3L)
  if (length(Lower)) {
    missed_low <- true_cv < Lower
    missed_high <- true_cv > Upper
    missed <- c(
      mean(missed_low), mean(missed_high),
      mean(missed_low | missed_high)
    )
  }

  Summary_of_Results <- data.frame(
    term = c(
      "mean_cv", "median_cv", "sd_cv", "mean_ci_width", "median_ci_width",
      "sd_ci_width",
      "pct_ci_less_width", "pct_ci_miss_low", "pct_ci_miss_high",
      "total_type_I_error",
      "total_N", "true_cv", "supposed_cv", "width", "conf_level",
      if (!is.null(assurance)) "assurance"
    ),
    value = c(
      mean(Obs_CV), median(Obs_CV), (var(Obs_CV))^0.5, mean(Width_finite),
      median(Width_all), (var(Width_finite))^0.5,
      if (is.null(width)) NaN else mean(Width_all <= width), missed,
      N, true_cv,
      if (is.null(supposed_cv)) NA_real_ else supposed_cv,
      if (is.null(width)) NA_real_ else width,
      conf_level,
      if (!is.null(assurance)) assurance
    )
  )

  out <- .as_dmar_tbl(Summary_of_Results,
    conf_level = conf_level,
    subclass = "dmar_ss_aipe_cv_sensitivity"
  )
  # The record of the run (.ss_sens_simulation() in R/dmar_tidiers.R), with
  # the count of infinite widths this function adds to it.
  simulation <- .ss_sens_simulation(G, has_interval, met_width, conf_level)
  n_infinite_width <- sum(is.infinite(Width_all))
  simulation$n_infinite_width <- n_infinite_width
  if (assurance_method == "exact") {
    simulation$unconditional_width_probability <- if (is.null(
      width
    )) NA_real_ else mean(met_width)
  }
  attr(out, "simulation") <- simulation
  # An interval with an infinite upper limit is a valid interval of
  # ci_cv(), which signals nothing for it; what the reader of this table
  # needs to know is how such replications enter the rows, so they are
  # reported once, from the count.
  if (n_infinite_width > 0L) {
    .dmar_warn(
      c(
        sprintf(
          base::paste0(
            "In %d of the %d replications the upper limit of the ",
            "confidence interval was infinite; such an interval "
          ),
          n_infinite_width, G
        ),
        if (!is.null(width)) "counts as not meeting the width target and ",
        base::paste0(
          "is left out of mean_ci_width and sd_ci_width (median_ci_width ",
          "is over every width)."
        )
      ),
      "replications_with_infinite_limit",
      n_replications = n_infinite_width, G = G
    )
  }
  .dmar_seal_result(out)
}

# The line beneath a table of ss_aipe_cv_sensitivity() that states how many
# intervals had an infinite upper limit, read from the `simulation`
# attribute and placed after the line on the replications that the default
# method (.dmar_tbl_footer.default() in R/dmar_output_helpers.R) writes.
#' @exportS3Method .dmar_tbl_footer dmar_ss_aipe_cv_sensitivity
#' @noRd
.dmar_tbl_footer.dmar_ss_aipe_cv_sensitivity <- function(x, ...) {
  lines <- NextMethod()
  simulation <- attr(x, "simulation", exact = TRUE)
  if (!isTRUE(simulation[["n_infinite_width"]] > 0L)) {
    return(lines)
  }
  own <- c(simulation = sprintf(
    "Intervals with an infinite upper limit: %d of %d",
    simulation[["n_infinite_width"]], simulation[["returned"]]
  ))
  at <- match("simulation", names(lines), nomatch = 0L)
  c(lines[seq_len(at)], own, lines[seq_len(length(lines) - at) + at])
}
