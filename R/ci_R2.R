#' Confidence Interval for the Population Squared Multiple Correlation
#' Coefficient
#'
#' Constructs a confidence interval for the population squared multiple
#' correlation coefficient \eqn{\rho^2} by inverting the sampling
#' distribution of the sample \eqn{R^2}. The confidence interval is for the
#' population value \eqn{\rho^2}; the required input is the corresponding
#' sample value, the observed sample squared multiple correlation coefficient
#' \eqn{R^2} (or, equivalently, the observed \emph{F}-statistic and degrees of
#' freedom). The right choice of sampling
#' distribution, and so the right interval, depends on whether the
#' predictors are treated as random draws from a joint multivariate normal
#' distribution (the default and the typical case in the behavioral,
#' educational, and social sciences) or as fixed by design (planned dosing
#' levels, factorial covariates, etc.). The function selects the sampling
#' distribution via \code{random_predictors} and inverts the corresponding
#' noncentral distribution; the construction is the regression analog of
#' a noncentral distribution based CI on a standardized effect size
#' (Steiger & Fouladi, 1992; Kelley, 2007).
#'
#' @param R2 Observed value of the sample squared multiple correlation
#'   coefficient
#' @param df_1 Numerator degrees of freedom
#' @param df_2 Denominator degrees of freedom
#' @param conf_level Nominal confidence level (default \code{0.95}).
#'   A numeric level must be greater than 0 and less than 1.
#' @param random_predictors Whether or not the predictor variables are random or
#'   fixed (random is default)
#' @param F_value Obtained \emph{F}-value
#' @param N Sample size
#' @param p Number of predictors
#' @param alpha_lower Type I error for the lower confidence limit
#' @param alpha_upper Type I error for the upper confidence limit. The table
#'   records \code{1 - alpha_lower - alpha_upper} as the nominal level. When the
#'   two tail areas differ, it also records both areas, which the line beneath
#'   the printed table, \code{\link{results_sentence}}, and the
#'   \code{alpha_lower} and \code{alpha_upper} columns of \code{tidy()} state;
#'   with a tail area of 0 the interval is a one-sided confidence bound.
#' @param tol The convergence tolerance passed to \code{\link[stats]{uniroot}}
#'   when \code{random_predictors = FALSE} and the confidence limits are found
#'   by inverting the noncentral \emph{F} distribution (see
#'   \code{\link{ci_nc_F}}); ignored when
#'   \code{random_predictors = TRUE}, where each limit is found to about 12
#'   significant digits (see Details). The search can extend to the limit
#'   at 1.
#'
#' @details
#' In a nearly perfect regression the two limits can differ from one by
#' less than one part per million; with random predictors the distribution
#' is then evaluated from its characteristic function (see below). For a
#' fixed design, very large noncentralities may exceed
#' the Poisson summation limit of \code{\link{ci_nc_F}}. The calculation
#' then stops with a numerical condition. For example, this occurs at a
#' sample R-squared of .99999999 with five predictors and 50 cases.
#'
#' \strong{Fixed vs.\ random predictors.} The two regression models give
#' \emph{different} sampling distributions for the sample \eqn{R^2}, and
#' so different confidence intervals. Under fixed predictors the design
#' matrix is treated as constant in hypothetical replications of the
#' study, and the omnibus \eqn{F}-statistic
#' \eqn{F = (R^2 / p) / ((1 - R^2) / (N - p - 1))} follows a noncentral
#' \emph{F} with \eqn{p} and \eqn{N - p - 1} degrees of freedom and
#' noncentrality \eqn{\lambda = N \rho^2 / (1 - \rho^2)} (Cohen, 1988); the
#' CI is obtained by inverting that distribution at the supplied
#' confidence level (see \code{\link{ci_nc_F}}). Under random
#' predictors the design matrix is itself a draw from a joint multivariate
#' normal distribution and the unconditional sampling distribution of the
#' sample \eqn{R^2} is due to Fisher (1928). \code{ci_R2} inverts that
#' exact distribution, which it evaluates as a negative binomial mixture of
#' beta distributions (Gurland, 1968, p. 280, Equations 38 and 39) or, for a
#' population value near 1 or a very large \eqn{N}, by numerical inversion
#' of its characteristic function (Gurland, 1968, Theorem 1; Gil-Pelaez,
#' 1951). This improves upon the three-moment noncentral \emph{F}
#' approximation of Lee (1971, Section 5.1), which Algina and Olejnik (2000)
#' inverted by bisection: with 1 to 8 predictors and 90 to 99 percent
#' confidence, the approximate limits differ from the exact ones by up to
#' about .06 with 10 cases and by less than .001 with 50 or more. Gatsonis
#' and Sampson (1989) document the comparison of random and fixed
#' predictors and show that treating random predictors
#' as fixed tends to over-state precision (and so under-state the CI
#' width); the discrepancy is modest at moderate to large \eqn{N} but
#' non-trivial at small \eqn{N} with moderate-to-large effects. In the
#' behavioral, educational, and social sciences predictor variables are
#' almost always random, so the default is
#' \code{random_predictors = TRUE}; pass \code{random_predictors = FALSE}
#' for designs in which the predictor variables are fixed by design.
#'
#' @return
#' With fixed predictors, \code{endpoint_diagnostics} distinguishes
#' inverted endpoints, a lower limit clamped to zero, a one-sided open
#' limit, and an unavailable upper limit (see \code{\link{ci_pvaf}}).
#' A 3-row \code{data.frame} with columns \code{term}, \code{value},
#' \code{prob_less}, and \code{prob_greater}. The rows are ordered
#' \code{"ci_lower"} (lower confidence limit on the population
#' \eqn{\rho^2}), \code{"R2"} (the sample squared multiple correlation
#' coefficient supplied by the user, the point estimate), and
#' \code{"ci_upper"} (upper confidence limit on the population
#' \eqn{\rho^2}), so the point estimate sits between its confidence limits.
#' The \code{prob_less} and \code{prob_greater} columns are \code{NA} on
#' the \code{"R2"} row. With fixed predictors
#' (\code{random_predictors = FALSE}) they hold, on the row of each limit,
#' the two tail areas at the observed \emph{F} of the noncentral \emph{F}
#' distribution whose noncentrality parameter corresponds to that limit:
#' \code{prob_less} is the area at or above the observed \emph{F} and
#' \code{prob_greater} the area at or below it (the reverse of the columns
#' of the same names in \code{\link{ci_nc_F}}), so \code{prob_less} is
#' \code{alpha_lower} on the \code{"ci_lower"} row and \code{prob_greater}
#' is \code{alpha_upper} on the \code{"ci_upper"} row. With a tail area of
#' 0 no limit is computed on that side (the lower limit is 0, or the upper
#' limit is 1), and the row of that limit holds the requested area, 0, and
#' its complement, 1. When \code{alpha_lower} is larger than 0 and the
#' observed \emph{F} is below the \code{alpha_lower} critical value, so
#' that the lower limit is 0, the \code{"ci_lower"} row holds the tail
#' areas of the central \emph{F} distribution, whose area at or above the
#' observed \emph{F} is the \emph{p}-value of the \emph{F}-test and is
#' larger than \code{alpha_lower}; those areas describe the central
#' distribution and not the coverage of the interval. Both columns are
#' \code{NA} on the \code{"ci_upper"} row when the upper limit is
#' undefined. With random predictors (\code{random_predictors = TRUE}) the
#' columns hold the requested tail areas in the same arrangement,
#' \code{alpha_lower} and its complement on the \code{"ci_lower"} row and
#' the complement of \code{alpha_upper} and \code{alpha_upper} on the
#' \code{"ci_upper"} row, whatever the limits are, except when the upper
#' limit is undefined.
#'
#' With random predictors (\code{random_predictors = TRUE}) each limit is
#' found by Newton's method on the exact distribution of the sample
#' \eqn{R^2}, to about 12 significant digits; with fixed predictors the
#' limits are found by inversion of the noncentral \emph{F} distribution.
#'
#' \strong{An undefined upper limit.} The upper limit is the population
#' value at which the probability of a sample \eqn{R^2} at or below the
#' observed one falls to \code{alpha_upper}. That probability is largest at
#' \eqn{\rho^2 = 0}, so when the observed \eqn{R^2} is at or below the
#' \code{alpha_upper} quantile of its distribution at \eqn{\rho^2 = 0}, no
#' population value is consistent with the sample at that level, and no
#' upper limit exists. The \code{"ci_upper"} row is then \code{NA} in its
#' value and in both tail columns, the lower limit is 0, and a warning of
#' class \code{dmar_result_qualified} says why; this holds for random and
#' for fixed predictors alike. With a 95 percent interval it happens in 2.5
#' percent of samples when \eqn{\rho^2 = 0} and less often for a larger
#' \eqn{\rho^2}; for example, \eqn{R^2 = .003} with \eqn{N = 50} and
#' \eqn{p = 3} is below the .025 quantile, .0046.
#'
#' @template fitted_table_value
#' @references
#' Algina, J. & Olejnik, S. (2000). Determining sample size for accurate
#' estimation of the squared multiple correlation coefficient.
#' \emph{Multivariate Behavioral Research, 35}, 119--137.
#'   \doi{10.1207/s15327906mbr3501_5}
#'
#' Cohen, J. (1988). \emph{Statistical power analysis for the behavioral
#'   sciences} (2nd ed.). Hillsdale, NJ: Lawrence Erlbaum.
#'
#' Fisher, R. A. (1928). The general sampling distribution of the multiple
#'   correlation coefficient. \emph{Proceedings of the Royal Society of
#'   London, Series A, 121}(788), 654--673. \doi{10.1098/rspa.1928.0224}
#'
#' Gatsonis, C., & Sampson, A. R. (1989). Multiple correlation: Exact
#'   power and sample size calculations. \emph{Psychological Bulletin,
#'   106}(3), 516--524.
#'
#' Gil-Pelaez, J. (1951). Note on the inversion theorem. \emph{Biometrika,
#'   38}(3--4), 481--482. \doi{10.1093/biomet/38.3-4.481}
#'
#' Gurland, J. (1968). A relatively simple form of the distribution of the
#'   multiple correlation coefficient. \emph{Journal of the Royal
#'   Statistical Society, Series B, 30}(2), 276--283.
#'   \doi{10.1111/j.2517-6161.1968.tb00726.x}
#'
#' Kelley, K. (2007). Confidence intervals for standardized effect sizes:
#' Theory, application, and implementation. \emph{Journal of Statistical
#' Software, 20}(8), 1--24.
#'   \doi{10.18637/jss.v020.i08}
#'
#' Kelley, K. (2008). Sample size planning for the squared multiple
#'   correlation coefficient: Accuracy in parameter estimation via narrow
#'   confidence intervals. \emph{Multivariate Behavioral Research, 43},
#'   524--555. \doi{10.1080/00273170802490632}
#'
#' Lee, Y.-S. (1971). Some results on the sampling distribution of the
#'   multiple correlation coefficient. \emph{Journal of the Royal
#'   Statistical Society, Series B, 33}(1), 117--130.
#'   \doi{10.1111/j.2517-6161.1971.tb00863.x}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge. (See Chapter 3 on \eqn{R^2} as a model comparison
#'   effect size.)
#'
#' Smithson, M. (2003). \emph{Confidence intervals}. Thousand Oaks, CA: Sage
#' Publications.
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
#' \code{\link{ss_aipe_R2}}, \code{\link{ci_nc_F}}, and
#' \code{\link{ci_sem_R2}} for a latent outcome in a fitted SEM.
#'
#' @examples
#' # For random predictor variables.
#' ci_R2(R2 = 0.25, N = 100, p = 5, conf_level = 0.95, random_predictors = TRUE)
#'
#' ci_R2(
#'   F_value = 6.266667, N = 100, p = 5, conf_level = 0.95,
#'   random_predictors = TRUE
#' )
#'
#' # For fixed predictor variables.
#' ci_R2(
#'   R2 = 0.25, N = 100, p = 5, conf_level = 0.95, random_predictors =
#'     FALSE
#' )
#'
#' ci_R2(
#'   F_value = 6.266667, N = 100, p = 5, conf_level = 0.95,
#'   random_predictors = FALSE
#' )
#'
#' # One sided confidence intervals when predictors are random.
#' ci_R2(
#'   R2 = 0.25, N = 100, p = 5, alpha_lower = 0.05, alpha_upper = 0,
#'   conf_level = NULL, random_predictors = TRUE
#' )
#'
#' ci_R2(
#'   R2 = 0.25, N = 100, p = 5, alpha_lower = 0, alpha_upper = 0.05,
#'   conf_level = NULL, random_predictors = TRUE
#' )
#'
#' # One sided confidence intervals when predictors are fixed.
#' ci_R2(
#'   R2 = 0.25, N = 100, p = 5, alpha_lower = 0.05, alpha_upper = 0,
#'   conf_level = NULL, random_predictors = FALSE
#' )
#'
#' ci_R2(
#'   R2 = 0.25, N = 100, p = 5, alpha_lower = 0, alpha_upper = 0.05,
#'   conf_level = NULL, random_predictors = FALSE
#' )
#'
#' @keywords multivariate htest regression
#'
#' @family confidence intervals for effect sizes
#'
#' @export

ci_R2 <- function(
  R2 = NULL, df_1 = NULL, df_2 = NULL, conf_level = 0.95,
  random_predictors = TRUE,
  F_value = NULL, N = NULL, p = NULL, alpha_lower = NULL,
  alpha_upper = NULL, tol = 1e-9
) {
  .dmar_check_conf_level(conf_level, null_ok = TRUE)
  .dmar_check_numbers("ci_R2", c("R2", "N", "p"))

  # Local helper: tag every return value with the dmar_ci_R2 class
  # so generics::tidy / generics::glance dispatch. Carries R2 and
  # conf_level on attributes so the methods can reach them.
  # conf_level is nulled out below once converted to symmetric
  # alpha_lower / alpha_upper, so recover it from those when needed.
  add_class <- function(df) {
    attr(df, "R2") <- R2
    cl <- conf_level
    if (is.null(cl) && !is.null(alpha_lower) && !is.null(alpha_upper)) {
      cl <- 1 - alpha_lower - alpha_upper
    }
    attr(df, "conf_level") <- cl
    attr(df, "tail_areas") <- .tail_areas(alpha_lower, alpha_upper)
    class(df) <- c("dmar_ci_R2", "dmar_tbl", "data.frame")
    df <- .dmar_seal_result(df)
    df
  }


  if ((!is.null(N) || !is.null(p)) && (!is.null(df_1) || !is.null(df_2))) {
    .dmar_refuse_argument(
      base::c(
        "Either specify \'df_1\' and \'df_2\' or \'N\' and \'p,\' but ",
        "not both combinations."
      ),
      arg = c("df_1", "df_2", "N")
    )
  }

  if (!is.null(N) && !is.null(p) && is.null(df_1) && is.null(df_2)) {
    df_1 <- p
    df_2 <- N - p - 1
  }

  if (!is.null(df_1) && !is.null(df_2) && is.null(N) && is.null(p)) {
    N <- df_1 + df_2 + 1
    p <- df_1
  }

  # The interval is for a model with at least one predictor and residual
  # degrees of freedom: p (df_1) at least 1 and N at least p + 2 (df_2 at
  # least 1). With N at most p + 1 the model fits every case exactly, and
  # the distribution of the sample R2 that the limits invert does not exist.
  if (is.null(df_1) || is.null(df_2)) {
    .dmar_refuse_argument(
      c(
        "Give the sample size and the number of predictors, either as 'N' ",
        "and 'p' or as the degrees of freedom 'df_1' (= p) and 'df_2' ",
        "(= N - p - 1); the interval depends on both."
      ),
      arg = c("N", "p", "df_1", "df_2")
    )
  }
  if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p < 1) {
    .dmar_refuse_argument(
      c(
        "'p', the number of predictors (df_1), must be a single number of at ",
        "least 1; ", .dmar_given(p), ". A squared multiple correlation is ",
        "that of a model with at least one predictor."
      ),
      arg = if (is.null(df_1)) "p" else "df_1", value = p
    )
  }
  if (!is.numeric(N) || length(N) != 1L || !is.finite(N) || N < p + 2) {
    .dmar_refuse_argument(
      c(
        "'N' must be at least p + 2 (df_2 = N - p - 1 at least 1); N = ",
        format(N), " and p = ", format(p), " were given. With N at most ",
        "p + 1 the model reproduces every case exactly, so the sample R2 is ",
        "1 whatever the population value, and no interval can be formed."
      ),
      arg = c("N", "p", "df_2"), N = N, p = p
    )
  }

  # Supplying alpha_lower / alpha_upper defines the coverage as
  # 1 - alpha_lower - alpha_upper, so the default conf_level must not also be
  # attached (its footer would mislabel, for example, a 90% interval as 95%).
  # Reject an explicitly supplied conf_level mixed with the alphas; otherwise
  # drop the default conf_level and let add_class() recover coverage from them.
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
    conf_level <- NULL
  }

  if (!is.null(conf_level) && is.null(alpha_lower) && is.null(alpha_upper)) {
    if (!is.numeric(conf_level) || length(conf_level) != 1L || is.na(
      conf_level
    ) ||
      conf_level <= 0 || conf_level >= 1) {
      .dmar_refuse_argument(
        "'conf_level' must be a single number in (0, 1).",
        arg = "conf_level"
      )
    }
    alpha_lower <- alpha_upper <- (1 - conf_level)/2
    conf_level <- NULL
  }

  # Use the fast-path internals on the hot path to skip the per-call
  # data.frame allocation in convert_R2_f / convert_f_R2 /
  # convert_lambda_R2; behavior is identical, the public functions
  # are unchanged. ci_R2 is called thousands of times per
  # ss_aipe_R2() invocation, so the difference matters.
  # A sample R2 lies in [0, 1), and is below 1 whenever the model has
  # residual degrees of freedom and the outcome has residual variation; an
  # F statistic is at least 0. Each is checked as given, and an R2 computed
  # from an F statistic is checked again (an infinite F gives an R2 of 1).
  check_R2 <- function(R2) {
    if (!is.numeric(R2) || length(R2) != 1L || !is.finite(R2) || R2 < 0 ||
          R2 >= 1) {
      .dmar_refuse_argument(
        c(
          "'R2' must be a single number that is at least 0 and below 1; ",
          .dmar_given(R2), ". A sample squared multiple correlation is never ",
          "negative, and it is 1 only when the model reproduces every case ",
          "exactly, where no interval is formed."
        ),
        arg = "R2", value = R2
      )
    }
  }
  if (!is.null(R2)) check_R2(R2)
  if (!is.null(F_value) &&
        (!is.numeric(F_value) || length(F_value) != 1L || is.na(F_value) ||
           F_value < 0)) {
    .dmar_refuse_argument(c(
      "'F_value' must be a single number of at least 0; ",
      .dmar_given(F_value), "."
    ), arg = "F_value", value = F_value)
  }

  if (is.null(F_value)) {
    F_value <- .convert_R2_f_fast(R2, df_1, df_2)
  }

  if (is.null(R2)) {
    R2 <- .convert_f_R2_fast(F_value, df_1, df_2)
    check_R2(R2)
  }

  if (random_predictors == FALSE) {
    Limits <- .ci_nc_F_for(
      caller = "ci_R2",
      quantity = "the population squared multiple correlation coefficient",
      F_value = F_value, df_1 = df_1, df_2 = df_2, conf_level = NULL,
      tol = tol, alpha_lower = alpha_lower, alpha_upper = alpha_upper
    )

    lower_lambda <- Limits[["value"]][Limits[["term"]] == "ci_lower"]
    upper_lambda <- Limits[["value"]][Limits[["term"]] == "ci_upper"]
    achieved_alpha_lower <- if (alpha_lower == 0) {
      0
    } else {
      Limits[["prob_greater"]][Limits[["term"]] == "ci_lower"]
    }
    achieved_alpha_upper <- Limits[["prob_less"]][Limits[["term"]] ==
                                                    "ci_upper"]

    LL <- .convert_lambda_R2_fast(lower_lambda, N)
    UL <- if (is.infinite(upper_lambda)) 1 else .convert_lambda_R2_fast(
      upper_lambda, N
    )

    out <- data.frame(
      term = c("ci_lower", "R2", "ci_upper"),
      value = c(LL, R2, UL),
      prob_less = c(achieved_alpha_lower, NA_real_, 1 - achieved_alpha_upper),
      prob_greater = c(1 - achieved_alpha_lower, NA_real_, achieved_alpha_upper)
    )
    attr(out, "endpoint_diagnostics") <- .F_endpoint_diagnostics(
      lower_lambda, upper_lambda, alpha_lower, alpha_upper,
      achieved_alpha_lower, achieved_alpha_upper
    )
    return(add_class(out))
  }


  if (random_predictors == TRUE) {
    pul <- alpha_upper
    pll <- 1 - alpha_lower

    # P(R^2_sample <= R2_obs | rho^2) is monotone decreasing in rho^2, so its
    # largest value is at rho^2 = 0. When a limit's target probability exceeds
    # that maximum, the inversion has no solution in [0, 1) and the rho^2 limit
    # is 0 (the observed R^2 lies at or below that quantile of the null). This
    # test applies to both limits, including an observation below the
    # alpha_upper quantile under the null.
    C0 <- .random_R2_cdf(R2_obs = R2, rho2 = 0, N = N, p = p)

    # The upper limit is the rho^2 at which P(R^2 <= R2_obs | rho^2) falls
    # to alpha_upper. That probability is largest at rho^2 = 0, so when it
    # is already below alpha_upper there (the observed R^2 is
    # below the alpha_upper quantile of its distribution under rho^2 = 0)
    # no population value is consistent with the observed R^2 at that level:
    # the upper limit does not exist and is reported as NA, with a warning,
    # as ci_nc_F() reports it for fixed predictors.
    upper_undefined <- pul > 0 && C0 < pul
    if (upper_undefined) {
      .dmar_warn(
        paste(
          "The observed R2 is so small that even at a population squared",
          "multiple correlation of 0 the probability of a sample R2 at or",
          "below it is already below alpha_upper; the upper limit is",
          "undefined and reported as NA."
        ),
        "result_qualified"
      )
    }
    # When the probability at rho^2 = 0 is alpha_upper itself, the upper
    # limit is 0.
    ulrhosq <- if (pul == 0) {
      1
    } else if (upper_undefined) {
      NA_real_
    } else if (C0 == pul) {
      0
    } else {
      .random_R2_limit(R2, alpha_upper, N, p, lower_tail = TRUE)
    }

    llrhosq <- if (pll == 1) {
      0
    } else if (C0 <= pll) {
      0
    } else {
      .random_R2_limit(R2, alpha_lower, N, p, lower_tail = FALSE)
    }

    if (isTRUE(llrhosq > ulrhosq)) {
      .dmar_warn(
        base::c(
          "There is a problem; the lower limit is greater than the upper ",
          "limit (Are you at one of the boundaries of Rho^2 or is alpha ",
          "very large?)."
        ),
        "result_qualified"
      )
    }

    # The tail columns of an undefined upper limit are NA, as with fixed
    # predictors.
    up_less <- if (upper_undefined) NA_real_ else 1 - pul
    up_greater <- if (upper_undefined) NA_real_ else pul

    lower_tail <- if (alpha_lower == 0) 0 else if (llrhosq == 0) 1 - C0 else
      alpha_lower
    out <- data.frame(
      term = c("ci_lower", "R2", "ci_upper"), value = c(llrhosq, R2, ulrhosq),
      prob_less = c(lower_tail, NA_real_, up_less),
      prob_greater = c(1 - lower_tail, NA_real_, up_greater)
    )
    attr(out, "endpoint_diagnostics") <- .F_endpoint_diagnostics(
      llrhosq, ulrhosq, alpha_lower, alpha_upper, lower_tail, up_greater
    )
    add_class(out)
  }
}


#' Tidy / Glance Methods for ci_R2 Output
#'
#' Returns the standard broom-style one-row summary of the
#' \eqn{R^2} confidence interval: \code{term} (always
#' \code{"R2"}), \code{estimate}, \code{ci_lower},
#' \code{ci_upper}, \code{conf_level}.
#'
#' @param x A \code{dmar_ci_R2} object returned by \code{ci_R2}.
#' @param \dots Unused.
#' @return A one-row \code{data.frame} in broom convention, with
#'   \code{alpha_lower} and \code{alpha_upper} after \code{conf_level}
#'   for an interval whose tail areas differ (see
#'   \code{\link{dmar_tidiers}}).
#' @author Ken Kelley \email{kkelley@@nd.edu}
#' @examples
#' res <- ci_R2(R2 = 0.25, N = 100, p = 5)
#' generics::tidy(res)
#' generics::glance(res)
#' @importFrom generics tidy
#' @exportS3Method generics::tidy
tidy.dmar_ci_R2 <- function(x, ...) {
  .dmar_unused_dots(...)
  x <- .dmar_verified_result(x)
  .add_tail_columns(data.frame(
    term = "R2",
    estimate = attr(x, "R2"),
    ci_lower = x[["value"]][x[["term"]] == "ci_lower"],
    ci_upper = x[["value"]][x[["term"]] == "ci_upper"],
    conf_level = attr(x, "conf_level"),
    stringsAsFactors = FALSE
  ), x)
}

#' @rdname tidy.dmar_ci_R2
#' @importFrom generics glance
#' @exportS3Method generics::glance
glance.dmar_ci_R2 <- function(x, ...) {
  x <- .dmar_verified_result(x)
  tidy.dmar_ci_R2(x, ...)
}
