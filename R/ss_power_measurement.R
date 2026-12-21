#' Power for a One-Way ICC, Coefficient Alpha, a CV, or Population Omega Squared
#'
#' Plan an independent-subject design for a prespecified hypothesis, or check
#' power at a fixed sample size. The method and design differ by estimand.
#' @param true_icc,null_icc Alternative and null single-observation ICC for the
#'   balanced, one-way normal random-intercept model.
#' @param true_alpha,null_alpha Alternative and null coefficient alpha for
#'   multivariate normal parallel items with compound-symmetric covariance.
#' @param true_cv,null_cv Positive coefficients of variation for independent
#'   normal observations with positive population mean.
#' @param true_omega_squared Population proportion of variance explained by a
#'   fixed, balanced one-way treatment. The null is zero.
#' @param k Number of measurements on each subject for ICC, or parallel items
#'   for coefficient alpha.
#' @param a Number of equally sized treatment groups.
#' @param desired_power Target rejection probability. Default 0.85.
#' @param alpha_level Size of the test. Default 0.05.
#' @param alternative Direction of the alternative on the estimand scale.
#' @param specified_N Optional fixed number of subjects or observations.
#'   For one-way omega squared the sample is allocated equally across groups.
#' @details The ICC test uses the ratio of the between-subject to within-subject
#'   mean squares. Under ICC \eqn{r}, divide that ratio by
#'   \eqn{(1+(k-1)r)/(1-r)} to obtain an F variable with \eqn{N-1} and
#'   \eqn{N(k-1)} degrees of freedom. For alpha, the Feldt statistic uses
#'   \eqn{(1-\alpha_0)/(1-\hat\alpha)} and degrees of freedom \eqn{N-1} and
#'   \eqn{(N-1)(k-1)}. The CV test uses the signed noncentral t statistic
#'   \eqn{\sqrt{N}\bar X/S}, including samples with nonpositive means.
#'   The omega-squared planner uses the one-way omnibus F test and the
#'   population relation \eqn{f^2=\omega^2/(1-\omega^2)}.
#' @return A planning table with sample size and achieved power. For the ICC,
#'   alpha and CV tests a search also records power at the preceding sample
#'   size.
#' @references Donner, A., & Eliasziw, M. (1987). Sample size requirements for
#'   reliability studies. \emph{Statistics in Medicine, 6}, 441--448.
#'   Feldt, L. S., Woodruff, D. J., & Salih, F. A. (1987). Statistical inference
#'   for coefficient alpha. \emph{Applied Psychological Measurement, 11},
#'   93--103.
#' @examples
#' ss_power_icc(true_icc = .60, null_icc = .40, k = 3)
#' ss_power_alpha(true_alpha = .85, null_alpha = .75, k = 5)
#' ss_power_cv(true_cv = .30, null_cv = .45, alternative = "less")
#' ss_power_omega_squared(.10, a = 3)
#' @name ss_power_measurement
NULL

#' @rdname ss_power_measurement
#' @export
ss_power_icc <- function(true_icc, null_icc, k, desired_power = 0.85,
                         alpha_level = 0.05, alternative = "greater",
                         specified_N = NULL) {
  k <- .dmar_check_count(k, "k", min = 2L)
  .power_measurement(
    "icc", true_icc, null_icc, k, desired_power = desired_power,
    alpha = alpha_level, alternative = alternative, N = specified_N
  )
}

#' @rdname ss_power_measurement
#' @export
ss_power_alpha <- function(true_alpha, null_alpha, k, desired_power = 0.85,
                           alpha_level = 0.05, alternative = "greater",
                           specified_N = NULL) {
  k <- .dmar_check_count(k, "k", min = 2L)
  .power_measurement(
    "alpha", true_alpha, null_alpha, k, desired_power = desired_power,
    alpha = alpha_level, alternative = alternative, N = specified_N
  )
}

#' @rdname ss_power_measurement
#' @export
ss_power_cv <- function(
  true_cv, null_cv, desired_power = 0.85,
  alpha_level = 0.05,
  alternative = "greater", specified_N = NULL
) {
  .power_measurement(
    "cv", true_cv, null_cv, NULL, desired_power = desired_power,
    alpha = alpha_level, alternative = alternative, N = specified_N
  )
}

#' @rdname ss_power_measurement
#' @export
ss_power_omega_squared <- function(true_omega_squared, a, desired_power = 0.85,
                                   alpha_level = 0.05, specified_N = NULL) {
  if (!is.null(specified_N)) {
    a <- .dmar_check_count(a, "a", min = 2L)
    specified_N <- .dmar_check_count(specified_N, "specified_N", min = 2*a)
    if (specified_N %% a != 0) {
      .dmar_refuse_argument("Use equal integer group sizes for this design.",
        arg = "specified_N"
      )
    }
  }
  ss_power_one_way_anova(
    a = a, true_eta_squared = true_omega_squared,
    desired_power = desired_power, alpha_level = alpha_level,
    specified_N = specified_N
  )
}

.power_measurement <- function(
  measure, effect, null, k, desired_power, alpha,
  alternative, N
) {
  .dmar_check_alpha_level(alpha)
  .dmar_check_desired_power(desired_power)
  .dmar_check_method(alternative, "alternative")
  alternative <- match.arg(alternative, c("less", "greater", "two.sided"))
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!scalar(effect) || !scalar(null)) {
    .dmar_refuse_argument("Both population values must be finite scalars.",
      arg = NULL
    )
  }
  if (measure == "cv" && min(effect, null) <= 0 ||
        measure != "cv" && (min(effect, null) < 0 || max(effect, null) >= 1)) {
    .dmar_refuse_argument("Supply positive CVs or reliabilities in [0, 1).",
      arg = NULL
    )
  }
  if (is.null(N) && (effect == null || alternative == "greater" && effect <
                       null ||
                       alternative == "less" && effect > null)) {
    .dmar_refuse_argument(
      "The planning alternative must differ in the selected direction.",
      arg = "alternative"
    )
  }
  at <- function(n) {
    tail_area <- if (alternative == "two.sided") alpha/2 else alpha
    if (measure == "cv") {
      p <- function(lower) {
        cutoff <- .nc_t_quantile(
          if (lower) tail_area else 1 - tail_area,
          n - 1, sqrt(n)/null
        )
        .nc_t_prob(cutoff, n - 1, sqrt(n)/effect, lower_tail = lower)
      }
      # CV increases as the noncentrality of the statistic decreases.
      return(switch(alternative,
        greater = p(TRUE),
        less = p(FALSE),
        two.sided = p(TRUE) + p(FALSE)
      ))
    }
    d1 <- n - 1
    d2 <- if (measure == "icc") n*(k - 1) else d1*(k - 1)
    scale <- function(r) {
      if (measure == "icc") (1 + (k - 1)*r)/(1 - r) else 1/(1 - r)
    }
    multiplier <- scale(null)/scale(effect)
    p <- function(lower) {
      q <- .qf_exact(tail_area, d1, d2, lower_tail = lower)
      stats::pf(q*multiplier, d1, d2, lower.tail = lower)
    }
    switch(alternative,
      less = p(TRUE),
      greater = p(FALSE),
      two.sided = p(TRUE) + p(FALSE)
    )
  }
  search <- is.null(N)
  if (search) {
    below <- 1
    N <- 2
    while (at(N) < desired_power) {
      below <- N
      if (N >= .Machine$integer.max %/% 2) {
        .dmar_refuse_no_sample_size(paste0("ss_power_", measure), desired_power)
      }
      N <- 2*N
    }
    while (N - below > 1) {
      mid <- floor((below + N)/2)
      if (at(mid) >= desired_power) N <- mid else below <- mid
    }
  } else {
    N <- .dmar_check_count(N, "specified_N", min = 2L)
  }
  vals <- c(
    N = N, actual_power = at(N), power_previous = if (N > 2) at(
      N - 1
    ) else NA_real_,
    null_value = null, true_value = effect, alpha_level = alpha, k = k
  )
  if (search) names(vals)[1L] <- "necessary_N"
  out <- data.frame(term = names(vals), value = unname(vals))
  attr(out, "alternative") <- alternative
  attr(out, "measure") <- measure
  .as_dmar_tbl(out, subclass = "dmar_ss_power")
}
