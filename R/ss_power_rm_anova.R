#' Sample Size or Power for a One-Way Repeated Measures ANOVA Omnibus \emph{F}
#' Test
#'
#' Determine the necessary number of subjects (the total sample size \eqn{N}) to
#' achieve a desired level of statistical power for
#' the omnibus \emph{F} test of the within-subjects factor in a one-way repeated
#' measures ANOVA, or, given
#' a number of subjects, return the realized statistical power.
#'
#' @param a Number of measurement occasions (levels of the within-subjects
#'   factor)
#' @param true_f Cohen's \emph{f} effect size for the within-subjects factor
#'   (the population value); supply this or \code{true_eta_squared}, but not
#'   both
#' @param true_eta_squared Population eta squared (proportion of variance, on
#'   the relevant scale, accounted for by the within-subjects factor); supply
#'   this or \code{true_f}
#' @param true_cor Average correlation among the repeated measures (default 0).
#'   With \code{true_cor > 0}, the within-subjects test gains efficiency
#'   relative to a between-subjects analog
#' @param true_epsilon Greenhouse--Geisser / Huynh--Feldt sphericity adjustment
#'   in (0, 1] (default 1, sphericity assumed). When
#'   \code{true_epsilon < 1}, both numerator and denominator degrees of freedom
#'   are multiplied by
#'   \code{true_epsilon}
#' @param true_means Population means, as a vector of occasion means for one
#'   group or a group-by-occasion matrix for a split-plot design. The
#'   dimensions can supply omitted numbers of occasions and groups.
#' @param true_covariance Common covariance matrix of the repeated measures.
#' @param true_cor_matrix,true_sd Alternatively the full correlation matrix
#'   and a common within-occasion SD or a vector of occasion-specific SDs.
#' @param correction With population means, specify the analysis test:
#'   \code{"uncorrected"}, \code{"lower_bound"} (Box) or
#'   \code{"greenhouse_geisser"}. Fixed critical values use the weighted
#'   chi-square law of the numerator and denominator under the normal model.
#' @param method For Greenhouse--Geisser choose \code{"unirep"} for the
#'   Muller--Barton approximation to the expected estimated epsilon and a
#'   two-moment approximation to the alternative F distribution, or
#'   \code{"simulation"} to estimate epsilon and apply the corrected test
#'   in each replication. There is no method choice for the fixed tests.
#' @param G Number of replications per candidate size for simulation.
#' @param seed Optional simulation seed.
#' @param max_n_per_group Largest group size in a full-matrix search.
#'   Simulation search checks all sizes up to first attainment. Its chosen
#'   size is subject to Monte Carlo variability; the power MC standard
#'   error is reported at that size.
#' @inheritParams ss_power_c desired_power
#' @inheritParams ss_power_c alpha_level
#' @param specified_N Total sample size: the number of subjects, each measured
#'   at all \code{a} occasions; if specified, the function returns the realized
#'   power
#'
#' @details
#' This effect-size planning route uses a fixed population
#' \code{true_epsilon}. To plan a test that estimates Greenhouse--Geisser
#' epsilon from each sample, supply population means and a full covariance.
#'
#' Under the alternative hypothesis with sphericity (\code{true_epsilon = 1}),
#' the within-subjects \emph{F}
#' statistic follows a noncentral \emph{F} distribution with numerator df \eqn{a
#' - 1}, denominator df
#' \eqn{(N - 1)(a - 1)}, and noncentrality parameter
#' \eqn{\lambda = N a f^2 / (1 - \rho)}, where \eqn{N} is the number of
#' subjects, \eqn{f} is Cohen's \emph{f} (\code{true_f}) for the within-subjects
#' effect and \eqn{\rho} is the average correlation across the repeated measures
#' (\code{true_cor}; Maxwell, Delaney,
#' & Kelley, 2027). Setting \code{true_cor = 0} reduces to the between-subjects
#' expression.
#'
#' When sphericity is violated, supplying \code{true_epsilon} (e.g., a
#' Greenhouse--Geisser estimate)
#' rescales the test using the Muller--Barton convention: both numerator and
#' denominator
#' degrees of freedom are multiplied by \code{true_epsilon}, and the
#' noncentrality parameter is
#' likewise multiplied by \code{true_epsilon}. Smaller \code{true_epsilon}
#' therefore reduces power and
#' increases the necessary sample size.
#'
#' @return A \code{data.frame} with rows for \code{necessary_N} (or
#' \code{specified_N}), the number of subjects,
#'   \code{a}, \code{df_effect}, \code{df_error}, \code{noncentral_f_parm}, and
#'   \code{actual_power}.
#'   The result carries the \code{dmar_ss_power} class, so
#'   \code{\link[generics]{tidy}} and \code{\link[generics]{glance}} summarize
#'   it in broom convention (the reported size is the number of subjects).
#'
#' @template fitted_table_value
#' @references
#' Muller, K. E., & Barton, C. N. (1989). Approximate power for
#' repeated-measures ANOVA lacking sphericity. \emph{Journal of the American
#' Statistical Association, 84}(406), 549--555.
#' \doi{10.1080/01621459.1989.10478802}
#'
#' Imhof, J. P. (1961). Computing the distribution of quadratic forms in
#' normal variables. \emph{Biometrika, 48}(3--4), 419--426.
#' \doi{10.1093/biomet/48.3-4.419}
#'
#' Muller, K. E., Edwards, L. J., Simpson, S. L., & Taylor, D. J. (2007).
#' Statistical tests with accurate size and power for balanced linear mixed
#' models. \emph{Statistics in Medicine, 26}(19), 3639--3660.
#' \doi{10.1002/sim.2827}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#' experiments and analyzing data: A model comparison perspective} (4th ed.).
#' Routledge.
#'
#' Cohen, J. (1988). \emph{Statistical power analysis for the behavioral
#'   sciences} (2nd ed.). Hillsdale, NJ: Lawrence Erlbaum.
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{ss_power_one_way_anova}}, \code{\link{ss_power_pcm}}
#'
#' @section Full-matrix computation:
#'   The sampling design is balanced with independent, multivariate-normal
#'   participants and common covariance. UNIREP uses Muller and Barton
#'   (1989), \doi{10.1080/01621459.1989.10478802}, and Muller et al.
#'   (2007), \doi{10.1002/sim.2827}. The fixed critical-value power uses
#'   Imhof (1961), \doi{10.1093/biomet/48.3-4.419}. Simulation uses the
#'   joint normal/Wishart law of the contrast means and residual covariance.
#'
#' @examples
#' S <- 96*(diag(3)/2 + .5)
#' ss_power_rm_anova(
#'   true_means = c(10, 13, 16), true_covariance = S,
#'   correction = "greenhouse_geisser", method = "unirep",
#'   specified_N = 20
#' )
#'
#' # Plan for 80 percent power across four measurement occasions with f = .25
#' # and an average within-subject correlation of .50.
#' ss_power_rm_anova(a = 4, true_f = 0.25, true_cor = 0.5, desired_power = 0.80)
#'
#' # Same but with Greenhouse--Geisser epsilon = 0.75
#' ss_power_rm_anova(
#'   a = 4, true_f = 0.25, true_cor = 0.5, true_epsilon = 0.75,
#'   desired_power = 0.80
#' )
#'
#' # Realized power at N = 20 subjects, a = 4
#' ss_power_rm_anova(a = 4, true_f = 0.25, true_cor = 0.5, specified_N = 20)
#'
#' @keywords design htest
#' @seealso \code{\link{design_consequences}} for what a chosen design delivers:
#'   power, the Type S (sign) and Type M (exaggeration) errors of the
#'   significance filter, and the expected confidence interval width.
#'
#' @family sample size for power
#'
#' @export
ss_power_rm_anova <- function(
  a, true_f = NULL, true_eta_squared = NULL,
  true_cor = 0, true_epsilon = 1,
  desired_power = 0.85, alpha_level = 0.05,
  specified_N = NULL, true_means = NULL, true_covariance = NULL,
  true_cor_matrix = NULL, true_sd = NULL, correction = NULL, method = NULL,
  G = 10000L, seed = NULL, max_n_per_group = 100000L
) {
  full <- !is.null(true_means) || !is.null(true_covariance) ||
    !is.null(true_cor_matrix) || !is.null(true_sd)
  if (full) {
    if (!is.null(true_f) || !is.null(true_eta_squared) ||
          !missing(true_cor) || !missing(true_epsilon)) {
      .dmar_refuse_argument(
        "Choose the scalar-effect or the full-matrix parameterization.",
        arg = c("true_means", "true_f", "true_cor")
      )
    }
    if (is.null(correction)) {
      .dmar_refuse_argument(
        "Specify the analysis correction with population means.",
        arg = "correction"
      )
    }
    if (!is.numeric(true_means) || !is.null(dim(true_means)) ||
      (!missing(a) && !identical(as.double(a), as.double(length(
        true_means
      ))))) {
      .dmar_refuse_argument("Give one population mean for each occasion.",
        arg = c("true_means", "a")
      )
    }
    occasions <- length(true_means)
    covariance <- .rm_planning_covariance(
      true_covariance, true_cor_matrix,
      true_sd, occasions
    )
    return(.rm_power_design(
      true_means, covariance, correction, "within",
      method,
      desired_power, alpha_level, specified_N,
      G, seed, max_n_per_group
    ))
  }
  if (!is.null(correction) || !is.null(method) || !is.null(seed) ||
        !missing(G) || !missing(max_n_per_group)) {
    .dmar_refuse_argument(
      "These planning options need population means and covariance.",
      arg = c("true_means", "correction", "method")
    )
  }
  .dmar_check_alpha_level(alpha_level)
  .dmar_check_numbers("ss_power_rm_anova", "true_f")
  if (!is.numeric(a) || length(a) != 1L || a < 2 || a != as.integer(a)) {
    .dmar_refuse_argument(
      "'a' must be a single integer >= 2 (number of measurement occasions).",
      arg = "a"
    )
  }
  if (!is.null(true_f) && !is.null(true_eta_squared)) {
    .dmar_refuse_argument(
      "Specify either 'true_f' or 'true_eta_squared', not both.",
      arg = c("true_f", "true_eta_squared")
    )
  }
  if (is.null(true_f) && is.null(true_eta_squared)) {
    .dmar_refuse_argument(
      "Specify exactly one of 'true_f' or 'true_eta_squared'.",
      arg = c("true_f", "true_eta_squared")
    )
  }
  if (!is.null(true_eta_squared)) {
    if (true_eta_squared <= 0 || true_eta_squared >= 1) {
      .dmar_refuse_argument(
        "'true_eta_squared' must be in (0, 1).",
        arg = "true_eta_squared"
      )
    }
    true_f <- sqrt(true_eta_squared/(1 - true_eta_squared))
  }
  if (true_f <= 0) {
    .dmar_refuse_argument(
      "'true_f' must be positive.",
      arg = "true_f"
    )
  }
  if (!is.numeric(true_cor) || length(true_cor) != 1L || true_cor <= -1 ||
        true_cor >= 1) {
    .dmar_refuse_argument(
      "'true_cor' must be a single numeric value in (-1, 1).",
      arg = "true_cor"
    )
  }
  if (!is.numeric(true_epsilon) || length(true_epsilon) != 1L || true_epsilon <=
        0 || true_epsilon > 1) {
    .dmar_refuse_argument(
      "'true_epsilon' must be a single numeric value in (0, 1].",
      arg = "true_epsilon"
    )
  }
  if (alpha_level <= 0 || alpha_level >= 1) {
    .dmar_refuse_argument(
      "'alpha_level' must be in (0, 1).",
      arg = "alpha_level"
    )
  }

  power_at <- function(N) {
    df_1 <- (a - 1)*true_epsilon
    df_2 <- (N - 1)*(a - 1)*true_epsilon
    if (df_2 <= 0) {
      return(NA_real_)
    }
    ncp <- (N*a*(true_f^2)/(1 - true_cor))*true_epsilon
    crit <- .qf_exact(alpha_level, df_1, df_2, lower_tail = FALSE)
    1 - pf(crit, df_1, df_2, ncp = ncp)
  }

  # An invalid desired_power is refused whether or not it is used: with a
  # specified sample size the power is computed, not planned for.
  if (!is.null(desired_power)) .dmar_check_desired_power(desired_power)
  if (!is.null(specified_N)) {
    if (specified_N < 2) {
      .dmar_refuse_argument(
        "'specified_N' (number of subjects) must be at least 2.",
        arg = "specified_N"
      )
    }
    pwr <- power_at(specified_N)
    df_1 <- (a - 1)*true_epsilon
    df_2 <- (specified_N - 1)*(a - 1)*true_epsilon
    out <- data.frame(
      term = c(
        "specified_N", "a", "df_effect", "df_error",
        "noncentral_f_parm", "actual_power"
      ),
      value = c(
        specified_N, a, df_1, df_2,
        (specified_N*a*(true_f^2)/(1 - true_cor))*true_epsilon, pwr
      )
    )
    class(out) <- c("dmar_ss_power", class(out))
    return(.as_dmar_tbl(out))
  }

  .dmar_check_desired_power(desired_power)

  # Evaluate the smallest admissible size before incrementing, so a target that
  # the minimum already attains returns that minimum rather than one above it.
  N_i <- 2
  pwr <- power_at(N_i)
  while (pwr < desired_power) {
    N_i <- N_i + 1
    if (N_i > 1e6) {
      .dmar_refuse_no_sample_size(
        "ss_power_rm_anova", desired_power,
        size = "sample size"
      )
    }
    pwr <- power_at(N_i)
  }
  out <- data.frame(
    term = c(
      "necessary_N", "a", "df_effect", "df_error", "noncentral_f_parm",
      "actual_power"
    ),
    value = c(
      N_i, a, (a - 1)*true_epsilon, (N_i - 1)*(a - 1)*true_epsilon,
      (N_i*a*(true_f^2)/(1 - true_cor))*true_epsilon, pwr
    )
  )
  class(out) <- c("dmar_ss_power", class(out))
  .as_dmar_tbl(out)
}
