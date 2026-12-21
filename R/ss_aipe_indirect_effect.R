# Sample size for AIPE on a mediated (indirect) effect ab.
#' Sample Size for AIPE on a Mediated (Indirect) Effect \eqn{ab}
#'
#' Determines the sample size needed for the confidence interval on a
#' mediated effect \eqn{ab} (the product of the \eqn{X \to M} and
#' \eqn{M \to Y} coefficients in a simple three-variable mediation model)
#' to have a desired mean full width. Choose the interval with
#' \code{ci_method} and the sample-size computation with \code{method}.
#'
#' @param true_std_reg_coef_a Anticipated population standardized
#'   regression coefficient of path \eqn{a}, \eqn{X \to M}. Numeric scalar
#'   in \eqn{(-1, 1)}.
#' @param true_std_reg_coef_b Anticipated population standardized
#'   regression coefficient of path \eqn{b}, \eqn{M \to Y} controlling for
#'   \eqn{X}. Numeric scalar in \eqn{(-1, 1)}.
#' @param width Desired full width of the confidence interval on
#'   \eqn{ab}.
#' @param method \code{"analytic"} evaluates the Wald width at the planning
#'   values. \code{"simulation"} estimates mean width across fitted studies
#'   for either interval. The default is analytic for the Wald interval
#'   and simulation for the Monte Carlo interval.
#' @param ci_method \code{"wald"} (default) for the symmetric delta-method
#'   interval, or \code{"monte_carlo"} for quantiles of products of draws
#'   from the estimated path coefficient distributions.
#' @inheritParams ss_aipe_icc conf_level
#' @param max_N Upper bound on the search over the total sample size;
#'   default \code{10000}.
#' @param D Number of Monte Carlo draws forming the interval within each
#'   simulated study when \code{ci_method = "monte_carlo"}; default
#'   \code{5000}. This is the same \code{D} the analysis-stage interval
#'   uses (see \code{\link{mediation_mbco}}), and it follows the same
#'   rule: at least 10 draws beyond each limit, which is 400 at the 95
#'   percent level (see \code{\link{dmar_bootstrap}}). A smaller value
#'   is refused unless \code{options(dmar.bootstrap_exploratory = TRUE)}
#'   is set. Used only for the Monte Carlo interval.
#' @param G The number of data sets generated at each candidate sample size when
#'   \code{method = "simulation"}; default \code{1000}. The mean simulated
#'   width carries a simulation error of about its standard deviation over
#'   \eqn{\sqrt{G}}; raise \code{G} for a sharper answer.
#' @param seed Optional integer seed for the Monte Carlo method, used
#'   locally (the caller's random number generator state is restored on
#'   exit). Default \code{NULL} draws the Monte Carlo replications from the
#'   current random number stream, which advances that stream.
#'
#' @return A \code{data.frame} with rows for the recommended
#'   sample size (\code{necessary_N}), the expected CI width at that size
#'   (\code{expected_width}), and the inputs echoed back: the planning
#'   values \code{true_std_reg_coef_a} and \code{true_std_reg_coef_b}, their
#'   product \code{true_std_indirect_effect} (the standardized indirect
#'   effect \eqn{ab}), \code{width}, and \code{conf_level}.
#'   The attributes \code{planning_method} and \code{ci_method} identify
#'   the computation and the interval. For a Monte Carlo interval the
#'   result also records the within-study draw count; see
#'   \code{\link{dmar_bootstrap}}.
#'
#' @template fitted_table_value
#' @details
#' \strong{The mediation model.} The simple mediator model is
#' \deqn{M = \alpha_1 + a X + \varepsilon_M,}
#' \deqn{Y = \alpha_2 + c' X + b M + \varepsilon_Y,}
#' with the indirect (mediated) effect of \eqn{X} on \eqn{Y} through
#' \eqn{M} equal to \eqn{ab} (MacKinnon, Lockwood, Hoffman, West, &
#' Sheets, 2002). Both methods plan on the standardized scale with no
#' direct effect: the planning population takes \eqn{X}, \eqn{M}, and
#' \eqn{Y} with unit variances and \eqn{c' = 0}, so
#' \code{true_std_reg_coef_a} and \code{true_std_reg_coef_b} are the
#' standardized paths \eqn{a} and \eqn{b}.
#'
#' \strong{The closed form.} Under the planning population the sampling
#' variance of \eqn{\hat a} is \eqn{(1 - a^2)/(N - 2)}. In the equation
#' for \eqn{Y} the mediator is regressed alongside \eqn{X}, with which
#' it is correlated at \eqn{a}, so the sampling variance of \eqn{\hat b}
#' carries the variance inflation factor \eqn{1/(1 - a^2)}:
#' \deqn{\mathrm{Var}(\hat b) \;=\;
#'         \frac{1 - b^2}{(N - 3)(1 - a^2)}.}
#' The estimators come from two separate equations and are uncorrelated,
#' so the delta method (Sobel, 1982) standard error of the product is
#' \deqn{\mathrm{SE}(\hat a \hat b) \;=\;
#'         \sqrt{\,a^2 \mathrm{Var}(\hat b) + b^2 \mathrm{Var}(\hat a)\,},}
#' and the closed form returns the smallest \eqn{N} at which the Wald
#' width \eqn{2 z_{1 - \alpha/2}\, \mathrm{SE}(\hat a \hat b)} is at or
#' below \code{width}. This approximates mean width by using population
#' planning values in the standard error.
#'
#' With \code{method = "simulation"}, each generated data set is fit with
#' both mediation regressions. The Wald interval uses the fitted delta
#' method standard error (Sobel, 1982). The Monte Carlo interval uses
#' quantiles of products of draws from the fitted path distributions
#' (MacKinnon, Lockwood, & Williams, 2004). For the latter interval, use
#' \code{ci_method = "monte_carlo"} in \code{\link{mediation_mbco}} at
#' analysis. The search brackets the target mean width and refines the
#' bracket at integer sample sizes. Its result varies with the draws.
#'
#' \strong{Beyond the simple model.} The planning population assumes
#' standardized observed variables, one mediator, no covariates, and no
#' direct effect. With a nonzero direct effect the residual variance of
#' \eqn{Y} is \eqn{1 - b^2 - c'^2 - 2abc'} rather than \eqn{1 - b^2}, so
#' assuming \eqn{c' = 0} errs toward a larger sample whenever
#' \eqn{c'(c' + 2ab) > 0} (consistent mediation) and toward a smaller
#' one otherwise. When the direct effect, covariates, several mediators,
#' or latent variables matter to the design, plan by simulation from the
#' full model with \code{\link{ss_aipe_composite_sem}}, labeling the
#' paths and defining the indirect effect via \code{ab := a*b}; its
#' intervals are the Wald intervals of the fitted model, the same target
#' as the closed form here. \code{\link{ss_aipe_indirect_effect_sensitivity}}
#' quantifies what a plan from this page delivers when the population
#' paths differ from the planning values.
#'
#' @references
#' Fritz, M. S., & MacKinnon, D. P. (2007). Required sample size to
#'   detect the mediated effect. \emph{Psychological Science, 18}(3),
#'   233--239. \doi{10.1111/j.1467-9280.2007.01882.x}
#'
#' Lachowicz, M. J., Preacher, K. J., & Kelley, K. (2018). A novel measure
#'   of effect size for mediation analysis.
#'   \emph{Psychological Methods, 23}(2), 244--261. \doi{10.1037/met0000165}
#'
#' MacKinnon, D. P., Lockwood, C. M., Hoffman, J. M., West, S. G., &
#'   Sheets, V. (2002). A comparison of methods to test mediation and
#'   other intervening variable effects. \emph{Psychological Methods,
#'   7}(1), 83--104. \doi{10.1037/1082-989X.7.1.83}
#'
#' MacKinnon, D. P., Lockwood, C. M., & Williams, J. (2004). Confidence
#'   limits for the indirect effect: Distribution of the product and
#'   resampling methods. \emph{Multivariate Behavioral Research, 39}(1),
#'   99--128. \doi{10.1207/s15327906mbr3901_4}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge.
#'
#' \enc{Muthén}{Muthen}, L. K., & \enc{Muthén}{Muthen}, B. O. (2002). How to use
#' a
#'   Monte Carlo study to decide on sample size and determine power.
#'   \emph{Structural Equation Modeling, 9}(4), 599--620.
#'   \doi{10.1207/S15328007SEM0904_8}
#'
#' Preacher, K. J., & Kelley, K. (2011). Effect size measures for mediation
#'   models: Quantitative strategies for communicating indirect effects.
#'   \emph{Psychological Methods, 16}(2), 93--115. \doi{10.1037/a0022658}
#'
#' Schoemann, A. M., Boulton, A. J., & Short, S. D. (2017).
#'   Determining power and sample size for simple and complex
#'   mediation models. \emph{Social Psychological and Personality
#'   Science, 8}(4), 379--386. \doi{10.1177/1948550617715068}
#'
#' Sobel, M. E. (1982). Asymptotic confidence intervals for indirect
#'   effects in structural equation models. \emph{Sociological
#'   Methodology, 13}, 290--312.
#'
#' Tofighi, D., & Kelley, K. (2020). Improved inference in mediation
#'   analysis: Introducing the model-based constrained optimization
#'   procedure. \emph{Psychological Methods, 25}(4), 496--515.
#'   \doi{10.1037/met0000259}
#'
#' Tofighi, D., & MacKinnon, D. P. (2011). RMediation: An R package for
#'   mediation analysis confidence intervals. \emph{Behavior Research
#'   Methods, 43}(3), 692--700. \doi{10.3758/s13428-011-0076-x}
#'
#' @seealso \code{\link{mediation_mbco}} for the analysis the plan
#'   feeds; \code{\link{ss_aipe_composite_sem}} for AIPE planning of an
#'   indirect effect in an arbitrary lavaan model;
#'   \code{\link{ss_aipe_indirect_effect_sensitivity}};
#'   \code{\link{ss_aipe_partial_r}},
#'   \code{\link{ss_aipe_semipartial_r}}, \code{\link{ss_aipe_rc}}
#'
#' @examples
#' ss_aipe_indirect_effect(0.40, 0.40, width = 0.20)
#' # Plan for a product-quantile interval using reduced replication counts.
#' ss_aipe_indirect_effect(
#'   0.40, 0.40, width = 0.20, method = "simulation",
#'   ci_method = "monte_carlo", G = 100, D = 1000, seed = 113
#' )
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @keywords design
#'
#' @seealso \code{\link{design_consequences}} for what a chosen design delivers:
#'   power, the Type S (sign) and Type M (exaggeration) errors of the
#'   significance filter, and the expected confidence interval width.
#'
#' @family AIPE sample size planning
#'
#' @export

ss_aipe_indirect_effect <- function(true_std_reg_coef_a,
                                    true_std_reg_coef_b, width,
                                    method = "analytic",
                                    conf_level = 0.95,
                                    max_N = 10000L,
                                    D = 5000L,
                                    G = 1000L,
                                    seed = NULL, ci_method = "wald") {
  ci_method <- .indirect_plan_ci_method(ci_method)
  if (missing(method) && ci_method == "monte_carlo") method <- "simulation"
  method <- .ss_aipe_method(method, "ss_aipe_indirect_effect")
  if (method == "analytic" && ci_method == "monte_carlo") {
    .dmar_refuse_argument(
      "The Monte Carlo interval requires method = 'simulation'.", arg = "method"
    )
  }
  .dmar_check_conf_level(conf_level)
  if (!missing(width)) .dmar_check_width(width)
  if (!missing(G) && method != "simulation") {
    .dmar_refuse_argument("G counts studies for the Monte Carlo search.",
      arg = "G"
    )
  }
  if (!missing(D) && ci_method != "monte_carlo") {
    .dmar_refuse_argument(
      "Set 'ci_method' to 'monte_carlo' to request coefficient draws.",
      arg = "D"
    )
  }
  if (!is.numeric(true_std_reg_coef_a) || length(true_std_reg_coef_a) != 1L ||
        abs(true_std_reg_coef_a) >= 1) {
    .dmar_refuse_argument(
      "'true_std_reg_coef_a' must be a single value in (-1, 1).",
      arg = "true_std_reg_coef_a"
    )
  }
  if (!is.numeric(true_std_reg_coef_b) || length(true_std_reg_coef_b) != 1L ||
        abs(true_std_reg_coef_b) >= 1) {
    .dmar_refuse_argument(
      "'true_std_reg_coef_b' must be a single value in (-1, 1).",
      arg = "true_std_reg_coef_b"
    )
  }
  if (!is.numeric(width) || length(width) != 1L || width <= 0) {
    .dmar_refuse_argument(
      "'width' must be a single positive number.",
      arg = "width"
    )
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
        conf_level <= 0 || conf_level >= 1) {
    .dmar_refuse_argument("'conf_level' must be in (0, 1).", arg = "conf_level")
  }
  n_min <- 10L
  if (!is.numeric(max_N) || length(max_N) != 1L || is.na(max_N) ||
        max_N != round(max_N) || max_N <= n_min) {
    .dmar_refuse_argument(
      c(
        "'max_N' must be a single whole number greater than ", n_min, "."
      ),
      arg = "max_N"
    )
  }
  max_N <- as.integer(max_N)
  # The Monte Carlo interval inside each simulated study is read from the
  # quantiles of D draws, so D follows the one rule for replications
  # (R/dmar_bootstrap.R). The closed form draws nothing; D is then held
  # only to being a count.
  D <- if (ci_method == "monte_carlo") {
    .dmar_check_B(D,
      arg = "D", tail = (1 - conf_level)/2,
      conf_level = conf_level
    )
  } else {
    .dmar_check_count(D, "D")
  }
  G <- .dmar_check_count(G, "G", min = 10L)
  # A supplied seed is local to this call; the caller's random number
  # generator state is restored on exit.
  .dmar_local_seed(seed)

  z_alpha <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)
  ab_hat <- true_std_reg_coef_a*true_std_reg_coef_b

  # Delta method width of the Wald interval at the planning values. The
  # b-hat variance carries the 1/(1 - a^2) variance inflation factor for
  # the correlation between M and X in the Y equation.
  closed_form_width_at_n <- function(n) {
    var_a <- (1 - true_std_reg_coef_a^2)/(n - 2)
    var_b <- (1 - true_std_reg_coef_b^2)/
      ((n - 3)*(1 - true_std_reg_coef_a^2))
    2*z_alpha*sqrt((true_std_reg_coef_a^2)*var_b +
                     (true_std_reg_coef_b^2)*var_a)
  }

  # Smallest n at which the closed-form width meets the target; the
  # width is strictly decreasing in n, so bracket by doubling and
  # bisect to adjacent integers.
  closed_form_n <- function() {
    if (closed_form_width_at_n(n_min) <= width) {
      return(n_min)
    }
    lo <- n_min
    hi <- n_min
    repeat {
      hi <- as.integer(min(max_N, 2*hi))
      if (closed_form_width_at_n(hi) <= width) break
      if (hi >= max_N) {
        if (method == "simulation") return(max_N)
        .dmar_refuse_argument(c(
          "Required sample size exceeds max_N = ", max_N,
          "; target width may be unattainable."
        ), arg = NULL)
      }
      lo <- hi
    }
    while (hi - lo > 1L) {
      mid <- lo + (hi - lo) %/% 2L
      if (closed_form_width_at_n(mid) <= width) hi <- mid else lo <- mid
    }
    hi
  }

  # Fit both regressions by their normal equations in each generated study.
  # The Wald interval uses their estimates and standard errors directly.
  # The product interval also draws D coefficient pairs.
  probs <- c((1 - conf_level)/2, 1 - (1 - conf_level)/2)
  mc_mean_width_at_n <- function(n) {
    widths <- numeric(G)
    sd_m <- sqrt(1 - true_std_reg_coef_a^2)
    sd_y <- sqrt(1 - true_std_reg_coef_b^2)
    for (g in seq_len(G)) {
      X <- stats::rnorm(n)
      M <- true_std_reg_coef_a*X + stats::rnorm(n, sd = sd_m)
      Y <- true_std_reg_coef_b*M + stats::rnorm(n, sd = sd_y)
      x <- X - mean(X)
      m <- M - mean(M)
      y <- Y - mean(Y)
      sxx <- sum(x*x)
      sxm <- sum(x*m)
      smm <- sum(m*m)
      smy <- sum(m*y)
      sxy <- sum(x*y)
      syy <- sum(y*y)
      a_hat <- sxm/sxx
      se_a <- sqrt(((smm - a_hat*sxm)/(n - 2))/sxx)
      det <- smm*sxx - sxm*sxm
      b_hat <- (smy*sxx - sxm*sxy)/det
      c_hat <- (smm*sxy - sxm*smy)/det
      se_b <- sqrt(((syy - b_hat*smy - c_hat*sxy)/(n - 3))*
                     sxx/det)
      limits <- .indirect_plan_limits(
        a_hat, b_hat, se_a, se_b, ci_method, z_alpha, probs, D
      )
      widths[g] <- diff(limits)
    }
    mean(widths)
  }

  if (method == "analytic") {
    n <- closed_form_n()
    expected_width <- closed_form_width_at_n(n)
  } else {
    # Start at the closed-form answer, bracket the crossing of the mean
    # simulated width geometrically, and bisect to adjacent integers.
    n0 <- closed_form_n()
    w0 <- mc_mean_width_at_n(n0)
    if (w0 <= width) {
      hi <- n0
      w_hi <- w0
      lo <- n_min - 1L
      while (hi > n_min) {
        cand <- max(n_min, min(as.integer(hi/1.25), hi - 1L))
        w_c <- mc_mean_width_at_n(cand)
        if (w_c <= width) {
          hi <- cand
          w_hi <- w_c
        } else {
          lo <- cand
          break
        }
      }
    } else {
      lo <- n0
      repeat {
        if (lo >= max_N) {
          .dmar_refuse_argument(c(
            "Required sample size exceeds max_N = ", max_N,
            "; target width may be unattainable."
          ), arg = NULL)
        }
        cand <- as.integer(min(max_N, ceiling(lo*1.25) + 1))
        w_c <- mc_mean_width_at_n(cand)
        if (w_c <= width) {
          hi <- cand
          w_hi <- w_c
          break
        }
        lo <- cand
      }
    }
    while (hi - lo > 1L) {
      mid <- lo + (hi - lo) %/% 2L
      w_c <- mc_mean_width_at_n(mid)
      if (w_c <= width) {
        hi <- mid
        w_hi <- w_c
      } else {
        lo <- mid
      }
    }
    n <- hi
    expected_width <- w_hi
  }

  out <- data.frame(
    term = c(
      "necessary_N", "expected_width", "true_std_reg_coef_a",
      "true_std_reg_coef_b", "true_std_indirect_effect",
      "width", "conf_level"
    ),
    value = c(
      n, expected_width, true_std_reg_coef_a, true_std_reg_coef_b,
      ab_hat, width, conf_level
    ),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  attr(out, "ci_method") <- ci_method
  out <- .as_dmar_tbl(out, conf_level = conf_level, subclass = "dmar_ss_aipe")
  # The request each simulated study ran is recorded, and a run below the
  # required number (options(dmar.bootstrap_exploratory = TRUE)) is marked
  # once for the call.
  if (ci_method == "monte_carlo") {
    out <- .dmar_boot_mark_planner(
      out, D,
      count_name = "D", tail = (1 - conf_level)/2, conf_level = conf_level,
      fun = "ss_aipe_indirect_effect", quantity = "the indirect effect",
      replications = "Monte Carlo draws"
    )
  }
  .ss_aipe_plan_record(out, method)
}

.indirect_plan_ci_method <- function(ci_method) {
  .dmar_check_method(ci_method, "ci_method")
  if (!ci_method %in% c("wald", "monte_carlo")) {
    .dmar_refuse_argument(
      "'ci_method' must be 'wald' or 'monte_carlo'.", arg = "ci_method"
    )
  }
  ci_method
}

.indirect_plan_limits <- function(a, b, se_a, se_b, ci_method, z, probs, D) {
  if (ci_method == "wald") {
    half_width <- z*sqrt((a^2)*(se_b^2) + (b^2)*(se_a^2))
    return(c(a*b - half_width, a*b + half_width))
  }
  products <- stats::rnorm(D, a, se_a)*stats::rnorm(D, b, se_b)
  stats::quantile(products, probs = probs, names = FALSE)
}
