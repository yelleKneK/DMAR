#' Sample Size Planning From the AIPE Perspective for Standardized ANCOVA
#' Contrasts
#'
#' Sample size planning from the accuracy in parameter estimation (AIPE)
#' perspective for standardized ANCOVA contrasts.
#'
#' @param true_contrast The population unstandardized ANCOVA (adjusted) contrast
#' @param true_sd_anova The population error standard deviation of the ANOVA
#'   model
#' @param true_sd_ancova The population error standard deviation of the ANCOVA
#'   model
#' @param true_std_contrast The population standardized ANCOVA (adjusted)
#'   contrast
#' @param true_sd_ratio The ratio of \code{true_sd_ancova} over
#'   \code{true_sd_anova}, greater than 0 and at most 1
#' @param true_cor The population correlation coefficient between the response
#'   and the covariate
#' @param divisor Which error standard deviation to be used in standardizing the
#'   contrast; the value can be either \code{"s_ancova"} or \code{"s_anova"}
#' @param c_weights Contrast weights
#' @param width The desired full width of the obtained confidence interval
#' @param conf_level Nominal confidence level. Default is \code{.95}, which
#'   gives a symmetric two-sided interval, the interval
#'   \code{\link{ci_sc_ancova}} reports. A level above .999999998, whose tail
#'   areas are below 1e-9, is refused.
#'   A numeric level must be greater than 0 and less than 1.
#' @param alpha_lower,alpha_upper The lower-tail and upper-tail Type I error
#'   rates, an alternative to \code{conf_level} (give \code{conf_level =
#'   NULL} with them). \code{\link{ci_sc_ancova}} reports intervals with
#'   equal tail areas only, so the two must be equal, and
#'   \code{alpha_lower = alpha_upper = a} plans the interval of
#'   \code{conf_level = 1 - 2a}. Unequal values are refused with a
#'   condition of class \code{dmar_argument_invalid}: they would plan for
#'   an interval no DMAR function reports. Each must be at least 1e-9:
#'   below it the noncentral \emph{t} limits lose accuracy (see "Small tail
#'   areas" in \code{\link{ci_nc_t}}).
#' @param assurance Requested probability that the full interval width is at
#'   most \code{width}. Supply a value greater than .5 and less than 1, with
#'   tail area \code{(1 - assurance)/2} at least 1e-9. With \code{NULL}, the
#'   target is the mean full width across repeated studies.
#' @param method \code{"analytic"} or \code{"simulation"}. The default is
#'   analytic for mean width and simulation for assurance. The analytic mean
#'   uses the interval width at the population planning values. Analytic
#'   assurance uses the published approximation of Lai and Kelley (2012).
#'   Simulation estimates the requested target from repeated ANCOVA samples.
#' @param G Number of simulated data sets per candidate sample size, at least
#'   100 (default 10000). Supply it only for \code{method = "simulation"}.
#' @param seed Optional whole-number seed for the simulation. A supplied seed
#'   restores the caller's random number state on exit. With \code{NULL}, the
#'   simulation draws from the current stream.
#'
#' @details
#' The sample size planning method this function is based on is developed in the
#' context of simple (i.e., one-response-one-covariate)
#' ANCOVA model and randomized design (i.e., same population covariate mean
#' across groups).
#'
#' An ANCOVA contrast can be standardized in at least two ways: (a) divided by
#' the error standard deviation of the
#' ANOVA model, (b) divided by the error standard deviation of the ANCOVA model.
#' This function can be used to analyze
#' both types of standardized ANCOVA contrasts.
#'
#' Not all of the effect size arguments need to be specified. When
#' \code{divisor="s_ancova"} the input is either (a) \code{true_std_contrast},
#' or (b) \code{true_contrast} (the unstandardized ANCOVA contrast) and
#' \code{true_sd_ancova}. When \code{divisor="s_anova"}, the valid input
#' combinations are (a) \code{true_std_contrast} and \code{true_sd_ratio};
#' (b) \code{true_std_contrast} and \code{true_cor}; or
#' (c) \code{true_contrast}, \code{true_sd_anova}, and \code{true_sd_ancova}.
#' With \code{divisor = "s_anova"} the ratio of the two standard deviations,
#' \eqn{\sqrt{1 - \rho^2}}, must be greater than 0 and at most 1, as it is in
#' every population (a covariate cannot raise the error variance), so
#' \code{true_cor} of 1 or -1 is refused there.
#'
#' \strong{The interval planned for.} The plan is for the interval of
#' \code{\link{ci_sc_ancova}}: the limits for the noncentrality parameter of
#' a noncentral \emph{t} on \eqn{N - J - 1} degrees of freedom at the
#' observed \emph{t} of the adjusted contrast, carried back to the scale of
#' the standardized contrast by the standard error
#' \eqn{\sqrt{C/n + (\sum_j c_j \bar{X}_j)^2 / SS_{W,X}}}, with
#' \eqn{C = \sum_j c_j^2}, \eqn{\bar{X}_j} the covariate means, and
#' \eqn{SS_{W,X}} the within-group sum of squares of the covariate (and, for
#' the divisor \code{"s_anova"}, by the ratio \eqn{s_{ANCOVA}/s_{ANOVA}}).
#' For the analytic mean-width plan, the interval is evaluated at the
#' population planning values with equal covariate means (Lai & Kelley, 2012,
#' Equations 21 and 28). This approximates its repeated-sampling mean width.
#' For analytic assurance, the published procedure substitutes a quantile of
#' the absolute noncentral \emph{t} statistic. It omits the random covariate
#' imbalance and treats the standard deviation ratio as known. The achieved
#' probability can fall below the requested assurance.
#'
#' Simulation uses equal-sized randomized groups, a single normally
#' distributed covariate with the same distribution in every group, a common
#' slope, and independent normal errors with constant variance. It samples the
#' sufficient statistics for the interval from \code{\link{ci_sc_ancova}},
#' including the realized covariate imbalance and, for \code{"s_anova"}, the
#' sampled standard deviation ratio. The same random draws are used across
#' candidate group sizes. The mean-width search targets the average simulated
#' width. The assurance search starts at the analytic mean-width plan and
#' targets the proportion of widths at or below the requested width.
#' With the residual SD as divisor, one residual degree of freedom gives
#' infinite mean width. A simulated mean-width plan excludes that design.
#' A mean width with infinite variance has no Monte Carlo standard error.
#' Very small width targets can require sample sizes beyond the numerical
#' precision of the noncentral limits. The search is bounded at
#' \eqn{2^{53}} per group.
#' Assess a selected design independently with
#' \code{\link{ss_aipe_sc_ancova_sensitivity}} and a fresh seed.
#'
#' @return
#' A table with \code{necessary_n_per_group} in the \code{term} column and the
#' selected number per group in \code{value}. The \code{planning_method}
#' attribute records the method. A simulated mean-width plan also reports
#' \code{mean_ci_width} and \code{G}, with the Monte Carlo standard error in
#' the \code{mean_width_mc_se} attribute. An assurance plan reports
#' \code{assurance} and \code{assurance_attained}. For the published
#' approximation the latter is \code{NA}. Simulated assurance also reports
#' \code{G}, with its Monte Carlo standard error in \code{assurance_mc_se}.
#' The attributes \code{assurance_method} and \code{assurance_probability}
#' describe how the assurance calculation was performed.
#'
#' @template fitted_table_value
#' @references
#' Kelley, K. (2007). Confidence intervals for standardized
#'   effect sizes: Theory, application, and implementation.
#'   \emph{Journal of Statistical Software, 20}(8), 1--24.
#'   \doi{10.18637/jss.v020.i08}
#'
#' Kelley, K., & Rausch, J. R. (2006). Sample size planning for the
#'   standardized mean difference: Accuracy in parameter estimation via
#'   narrow confidence intervals.
#'   \emph{Psychological Methods, 11}(4), 363--385.
#'   \doi{10.1037/1082-989X.11.4.363}
#'
#' Lai, K., & Kelley, K. (2012). Accuracy in parameter estimation for
#'   ANCOVA and ANOVA contrasts: Sample size planning via narrow
#'   confidence intervals.
#'   \emph{British Journal of Mathematical and Statistical Psychology, 65},
#'   350--370. \doi{10.1111/j.2044-8317.2011.02029.x}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge. (See Chapter 9.)
#'
#' Steiger, J. H., & Fouladi, R. T. (1997). Noncentrality interval
#'   estimation and the evaluation of statistical models. In L. L. Harlow,
#'   S. A. Mulaik, & J. H. Steiger (Eds.), \emph{What if there were no
#'   significance tests?} (pp. 221--257). Mahwah, NJ: Lawrence Erlbaum.
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{ss_aipe_sc}},
#' \code{\link{ss_aipe_sc_ancova_sensitivity}}
#'
#' @examples
#' ss_aipe_sc_ancova(true_std_contrast = 0.8, width = 0.5, c_weights = c(
#'   0.5,
#'   0.5, 0, -1
#' ))
#'
#' ss_aipe_sc_ancova(
#'   true_std_contrast = 0.8, true_sd_ratio = 0.6, width = 0.5,
#'   c_weights = c(0.5, 0.5, 0, -1), divisor = "s_anova"
#' )
#'
#' ss_aipe_sc_ancova(
#'   true_std_contrast = 0.5, true_cor = 0.4, width = 0.3,
#'   c_weights = c(0.5, 0.5, 0, -1), divisor = "s_anova"
#' )
#'
#' # Request the published analytical assurance plan explicitly.
#' ss_aipe_sc_ancova(
#'   true_std_contrast = 0.5, c_weights = c(1, -1), width = 0.5,
#'   assurance = 0.80, method = "analytic"
#' )
#' # Estimate a mean full width from randomized ANCOVA studies.
#' ss_aipe_sc_ancova(
#'   true_std_contrast = 0.5, c_weights = c(1, -1), width = 0.5,
#'   method = "simulation", G = 500L, seed = 113
#' )
#' @keywords design
#'
#' @seealso \code{\link{design_consequences}} for what a chosen design delivers:
#'   power, the Type S (sign) and Type M (exaggeration) errors of the
#'   significance filter, and the expected confidence interval width.
#'
#' @export


ss_aipe_sc_ancova <- function(
  true_contrast = NULL, true_sd_anova = NULL,
  true_sd_ancova = NULL, true_std_contrast = NULL, true_sd_ratio = NULL,
  true_cor = NULL, divisor = "s_ancova", c_weights, width,
  conf_level = 0.95,
  alpha_lower = NULL, alpha_upper = NULL,
  assurance = NULL,
  method = "analytic",
  G = 10000L, seed = NULL
) {
  .dmar_check_conf_level(conf_level, null_ok = TRUE)
  if (!missing(width)) .dmar_check_width(width)
  .dmar_check_assurance_single(assurance)
  # An assurance in (.5, 1), as in ss_aipe_sc(): no sample size attains 1.
  if (!is.null(assurance)) {
    if ((assurance <= 0) || (assurance >= 1)) {
      .dmar_refuse_argument(
        base::c(
          "The 'assurance' must either be NULL or some value greater ",
          "than zero and less than unity."
        ),
        arg = "assurance"
      )
    }
    if (assurance <= 0.50) {
      .dmar_refuse_argument(
        "The 'assurance' should be larger than 0.5 (but less than 1).",
        arg = "assurance"
      )
    }
    # The published step (method = "analytic") finds noncentral t
    # limits with tail areas of (1 - assurance) / 2 and 1 - assurance, held
    # to the floor on a tail area (R/dmar_conditions.R). The check is made
    # for either method, so that the two refuse the same assurances.
    .dmar_assurance_tail_floor(assurance)
  }
  .dmar_check_numbers("ss_aipe_sc_ancova", "true_std_contrast")
  if (missing(method) && !is.null(assurance)) method <- "simulation"
  method <- .ss_aipe_method(method, "ss_aipe_sc_ancova")
  .dmar_check_seed(seed)
  if (!missing(G) && method != "simulation") {
    .dmar_refuse_argument(
      "Supply 'G' only when method = \"simulation\".",
      arg = "G"
    )
  }
  if (divisor != "s_ancova" && divisor != "s_anova") {
    .dmar_refuse_argument(
      "The argument 'divisor' must be either 's_ancova' or 's_anova'",
      arg = "divisor"
    )
  }
  if (!is.null(true_sd_ratio)) {
    if (true_sd_ratio > 1 || true_sd_ratio < 0) {
      .dmar_refuse_argument(
        "'true_sd_ratio' must be larger than 0 and smaller than or equal to 1.",
        arg = "true_sd_ratio"
      )
    }
    if (!is.null(true_cor)) {
      .dmar_refuse_argument(
        base::c(
          "You just need to specify either 'true_sd_ratio' or 'true_",
          "cor', not both."
        ),
        arg = c("true_sd_ratio", "true_cor")
      )
    }
  }
  if (!is.null(true_cor)) {
    if (true_cor > 1 || true_cor < -1) {
      .dmar_refuse_argument(
        "'true_cor' must be no smaller than -1 and no larger than 1.",
        arg = "true_cor"
      )
    }
    true_sd_ratio <- sqrt(1 - true_cor^2)
  }

  # Resolve interval bounds (mirrors ss_aipe_sc / ci_nc_t contract):
  # supply either a symmetric conf_level (default .95) or a pair
  # alpha_lower/alpha_upper, but not both.
  alphas_supplied <- !is.null(alpha_lower) || !is.null(alpha_upper)
  if (alphas_supplied) {
    if (!missing(conf_level) && !is.null(conf_level)) {
      .dmar_refuse_argument(
        base::c(
          "Specify either 'conf_level' or both of 'alpha_lower' and ",
          "'alpha_upper'; you cannot mix them."
        ),
        arg = c("conf_level", "alpha_lower", "alpha_upper")
      )
    }
    if (is.null(alpha_lower) || is.null(alpha_upper)) {
      .dmar_refuse_argument(
        "Supply both 'alpha_lower' and 'alpha_upper' together.",
        arg = c("alpha_lower", "alpha_upper")
      )
    }
    if (alpha_lower <= 0 || alpha_upper <= 0 || alpha_lower + alpha_upper >=
          1) {
      .dmar_refuse_argument(
        base::c(
          "'alpha_lower' and 'alpha_upper' must be strictly positive and ",
          "sum to less than 1."
        ),
        arg = c("alpha_lower", "alpha_upper")
      )
    }
    # ci_sc_ancova() reports equal tails only (Lai & Kelley, 2012, p. 354).
    if (!isTRUE(all.equal(alpha_lower, alpha_upper, tolerance = 1e-10))) {
      .dmar_refuse_argument(
        c(
          "'alpha_lower' and 'alpha_upper' must be equal: ss_aipe_sc_ancova() ",
          "plans for the interval of ci_sc_ancova(), which has equal tail ",
          base::paste0(
            "areas (it takes conf_level only), so a plan for unequal ",
            "tails would "
          ),
          "be for an interval no DMAR function reports. Give conf_level, or ",
          "alpha_lower = alpha_upper."
        ),
        arg = c("alpha_lower", "alpha_upper"),
        alpha_lower = alpha_lower, alpha_upper = alpha_upper
      )
    }
  } else {
    if (is.null(conf_level) || !is.numeric(conf_level) || length(
      conf_level
    ) != 1 ||
      conf_level <= 0 || conf_level >= 1) {
      .dmar_refuse_argument(
        "'conf_level' must be a single number strictly between 0 and 1.",
        arg = "conf_level"
      )
    }
    alpha_lower <- (1 - conf_level)/2
    alpha_upper <- (1 - conf_level)/2
  }
  # The floor on a tail area (R/dmar_conditions.R).
  .dmar_check_tail_floor(alpha_lower, alpha_upper,
    conf_level = if (!alphas_supplied) conf_level,
    zero_ok = FALSE
  )

  if (abs(sum(c_weights)) > 1e-8) {
    .dmar_refuse_argument(
      "'c_weights' must sum to zero.",
      arg = "c_weights"
    )
  }
  # All-zero weights pass both rules and define no contrast; they stopped
  # with "missing value where TRUE/FALSE needed" (ss_aipe_sc_ancova()) or a
  # message about 'ncp' (ci_sc_ancova()).
  .dmar_check_contrast_nonzero(c_weights)
  if (sum(c_weights[c_weights > 0]) > 1) {
    .dmar_refuse_argument(
      base::c(
        "The positive values of 'c_weights' must not sum to more than 1; ",
        "give the weights as fractions, such as c(1/2, 1/2, -1)."
      ),
      arg = "c_weights"
    )
  }

  # The planning value on the scale of the divisor and the ratio
  # sigma_ancova / sigma_anova (1 for the divisor s_ancova).
  if (divisor == "s_ancova") {
    if (is.null(true_std_contrast)) {
      if (is.null(true_contrast) || is.null(true_sd_ancova)) {
        .dmar_refuse_argument(
          base::c(
            "You must specify either 'true_std_contrast', or both 'true_",
            "contrast' and 'true_sd_ancova'."
          ),
          arg = c("true_std_contrast", "true_contrast", "true_sd_ancova")
        )
      }
      true_std_contrast <- true_contrast/true_sd_ancova
    }
    ratio <- 1
  } else {
    if (!is.null(true_contrast) || !is.null(true_sd_anova) || !is.null(
      true_sd_ancova
    )) {
      if (is.null(true_contrast) || is.null(true_sd_anova) || is.null(
        true_sd_ancova
      )) {
        .dmar_refuse_argument(
          base::c(
            "'true_contrast', 'true_sd_anova', and 'true_sd_ancova' must ",
            "be all specified."
          ),
          arg = c("true_contrast", "true_sd_anova", "true_sd_ancova")
        )
      }
    }
    if (!is.null(true_std_contrast) || !is.null(true_sd_ratio)) {
      if (is.null(true_std_contrast) || is.null(true_sd_ratio)) {
        .dmar_refuse_argument(
          base::c(
            "Both 'true_std_contrast' and 'true_sd_ratio' (or 'true_",
            "cor') must be specified"
          ),
          arg = c("true_std_contrast", "true_sd_ratio", "true_cor")
        )
      }
    }
    if (is.null(true_sd_ratio)) {
      true_sd_ratio <- true_sd_ancova/true_sd_anova
      true_std_contrast <- true_contrast/true_sd_anova
    }
    # sqrt(1 - rho^2) is in (0, 1] in every population.
    if (!(true_sd_ratio > 0 && true_sd_ratio <= 1)) {
      .dmar_refuse_argument(
        c(
          base::paste0(
            "With divisor = \"s_anova\" the ratio of the ANCOVA to the ",
            "ANOVA error "
          ),
          "standard deviation, sqrt(1 - rho^2), must be greater than 0 and at ",
          "most 1; ", format(true_sd_ratio), " was given or implied by ",
          "'true_sd_ratio', 'true_cor', or 'true_sd_ancova' / 'true_sd_anova'."
        ),
        arg = c("true_sd_ratio", "true_cor", "true_sd_ancova", "true_sd_anova"),
        value = true_sd_ratio
      )
    }
    ratio <- true_sd_ratio
  }

  n_0 <- .sc_ancova_plan_width(
    true_std_contrast, ratio, c_weights, width,
    alpha_lower, alpha_upper
  )
  if (is.null(assurance) && method == "analytic") {
    out <- .as_dmar_tbl(data.frame(term = "necessary_n_per_group", value = n_0),
      conf_level = conf_level, subclass = "dmar_ss_aipe",
      planning_inputs = list(
        c_weights = c_weights, width = width, alpha_lower = alpha_lower,
        alpha_upper = alpha_upper, assurance = assurance, divisor = divisor,
        true_std_contrast = true_std_contrast, true_sd_ratio = ratio
      )
    )
    return(.ss_aipe_plan_record(out, method))
  }

  # The published plan of Lai and Kelley (2012), method =
  # "analytic", which does not compute the probability it attains; with
  # equal tails a contrast and its negative get one plan.
  if (method == "analytic") {
    n <- .sc_ancova_published_assurance(
      true_std_contrast, ratio, c_weights,
      width, alpha_lower, alpha_upper,
      assurance
    )
    out <- .as_dmar_tbl(
      data.frame(
        term = c(
          "necessary_n_per_group", "assurance",
          "assurance_attained"
        ),
        value = c(n, assurance, NA_real_)
      ),
      conf_level = conf_level, subclass = "dmar_ss_aipe",
      planning_inputs = list(
        c_weights = c_weights, width = width, alpha_lower = alpha_lower,
        alpha_upper = alpha_upper, assurance = assurance, divisor = divisor,
        true_std_contrast = true_std_contrast, true_sd_ratio = ratio
      )
    )
    out <- .ss_aipe_assurance_record(out, method, "not computed")
    return(.ss_aipe_plan_record(out, method))
  }

  G <- .dmar_check_count(G, "G", min = 100L, reason = paste0(
    "At least 100 simulated studies are required at each candidate ",
    "sample size."
  ))
  .dmar_local_seed(seed)
  if (is.null(assurance)) {
    step <- .sc_ancova_mean_n(
      n_0, c_weights, true_std_contrast/ratio, divisor, ratio,
      width, alpha_lower, alpha_upper, G
    )
    out <- .as_dmar_tbl(data.frame(
      term = c("necessary_n_per_group", "mean_ci_width", "G"),
      value = c(step[["n"]], step[["mean"]], G)
    ), conf_level = conf_level, subclass = "dmar_ss_aipe",
    planning_inputs = list(
      c_weights = c_weights, width = width, alpha_lower = alpha_lower,
      alpha_upper = alpha_upper, assurance = assurance, divisor = divisor,
      true_std_contrast = true_std_contrast, true_sd_ratio = ratio
    ))
    attr(out, "mean_width_mc_se") <- step[["se"]]
    return(.ss_aipe_plan_record(out, method))
  }
  # The assurance search starts at the analytic plan for |contrast|.
  if (true_std_contrast < 0) {
    n_0 <- .sc_ancova_plan_width(
      -true_std_contrast, ratio, c_weights, width,
      alpha_lower, alpha_upper
    )
  }
  # The simulated step.
  step <- .sc_ancova_assurance_n(
    n_0, c_weights,
    delta_e = true_std_contrast/ratio, divisor = divisor,
    ratio = ratio, width = width, alpha_lower = alpha_lower,
    alpha_upper = alpha_upper, assurance = assurance, G = G
  )
  out <- .as_dmar_tbl(
    data.frame(
      term = c(
        "necessary_n_per_group", "assurance",
        "assurance_attained", "G"
      ),
      value = c(step[["n"]], assurance, step[["attained"]], G)
    ),
    conf_level = conf_level, subclass = "dmar_ss_aipe",
    planning_inputs = list(
      c_weights = c_weights, width = width, alpha_lower = alpha_lower,
      alpha_upper = alpha_upper, assurance = assurance, divisor = divisor,
      true_std_contrast = true_std_contrast, true_sd_ratio = ratio
    )
  )
  attr(out, "assurance_mc_se") <- step[["mc_se"]]
  out <- .ss_aipe_assurance_record(out, method, "simulation")
  .ss_aipe_plan_record(out, method)
}
