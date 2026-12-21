#' Complete, Minimal or Proportional Power for All Pairwise Comparisons
#'
#' @description Plan a balanced, fixed-effects one-way experiment with
#'   independent normal observations and a common variance. Specify the
#'   familywise success criterion and the single-step analysis procedure.
#' @param means Vector of population group means. Equal values identify
#'   true pairwise nulls. At least one pair must differ for planning.
#' @param sd Common positive within-group standard deviation.
#' @param criterion Plan for rejection of all false nulls (complete),
#'   at least one (minimal), or the mean proportion rejected (proportional).
#' @param procedure Tukey's all-pairs test, two-sided Bonferroni, Scheffe's
#'   all-contrasts critical value, or unadjusted two-sided t tests.
#' @param method Simulation evaluates general designs. Quadrature computes
#'   the joint probabilities for two groups, or four balanced groups
#'   whose means comprise two distinct pairs of equal values.
#' @param specified_n_per_group Optional group size for power evaluation.
#' @param G Number of Monte Carlo replications when simulating.
#' @param seed Optional simulation seed.
#' @param max_n_per_group Maximum group size to search.
#' @inheritParams ss_power_c desired_power alpha_level
#' @details Each replication draws independent group means and one
#'   shared residual mean square. This preserves dependence among tests.
#'   Complete and minimal power concern only pairs whose population
#'   means differ. True familywise error concerns at least one rejection
#'   among the pairs whose means coincide. Proportional power is also
#'   available directly as the mean of the marginal noncentral t powers.
#'   Simulation planning reuses the same underlying normal and uniform
#'   draws at each size and checks ascending sizes until first attainment.
#'   Monte Carlo error is computed from the replication-level outcome
#'   for each measure, including the fraction of false nulls rejected.
#' @return A fitted planning table with sample sizes, attained power for
#'   the chosen criterion, the three powers, true familywise error and,
#'   for simulation, a Monte Carlo standard error for each estimate.
#' @references Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027).
#'   \emph{Designing experiments and analyzing data} (4th ed.), Chapter 5.
#' @examples
#' ss_power_pairwise_family(c(54, 54, 46, 46),
#'   sd = 10, criterion = "complete",
#'   method = "quadrature", specified_n_per_group = 30
#' )
#' @export
ss_power_pairwise_family <- function(means, sd, criterion,
                                     procedure = c(
                                       "tukey", "bonferroni",
                                       "scheffe", "none"
                                     ),
                                     method = c("simulation", "quadrature"),
                                     desired_power = 0.85, alpha_level = 0.05,
                                     specified_n_per_group = NULL, G = 10000L,
                                     seed = NULL, max_n_per_group = 100000L) {
  .dmar_check_alpha_level(alpha_level)
  .dmar_check_desired_power(desired_power)
  .dmar_check_seed(seed)
  G <- .dmar_check_count(G, "G", min = 2L)
  max_n <- .dmar_check_count(max_n_per_group, "max_n_per_group", min = 2L)
  if (missing(criterion)) {
    .dmar_refuse_argument("Choose complete, minimal, or proportional power.",
      arg = "criterion"
    )
  }
  criterion <- match.arg(criterion, c("complete", "minimal", "proportional"))
  method <- match.arg(method)
  procedure <- match.arg(procedure)
  if (!is.numeric(means) || !is.null(dim(means)) || length(means) < 2L ||
        any(!is.finite(means)) || length(unique(means)) < 2L ||
        !is.numeric(sd) || length(sd) != 1L || !is.finite(sd) || sd <= 0) {
    .dmar_refuse_argument(
      "Give two or more finite, differing means and a positive SD.",
      arg = c("means", "sd")
    )
  }
  a <- length(means)
  sim <- method == "simulation"
  if (!sim && a != 2L && !(a == 4L && identical(as.integer(table(means)), c(
    2L,
    2L
  )))) {
    .dmar_refuse_argument("Use simulation for this configuration of means.",
      arg = "method"
    )
  }
  pairs <- utils::combn(a, 2L)
  difference <- (means[pairs[1L, ]] - means[pairs[2L, ]])/sd
  false <- difference != 0
  labels <- c("complete", "minimal", "proportional", "true_familywise_error")
  if (sim) {
    .dmar_local_seed(seed)
    normals <- matrix(stats::rnorm(as.double(G)*a), G, a)
    uniform <- stats::runif(G)
  }
  evaluate <- function(n) {
    df <- as.double(a)*(n - 1)
    cutoff <- switch(procedure,
      tukey = stats::qtukey(alpha_level, a, df, lower.tail = FALSE)/sqrt(2),
      bonferroni = stats::qt(alpha_level/(2*ncol(pairs)), df,
        lower.tail = FALSE
      ),
      scheffe = sqrt((a - 1)*.qf_exact(alpha_level, a - 1, df,
                       lower_tail = FALSE
                     )),
      none = stats::qt(alpha_level/2, df, lower.tail = FALSE)
    )
    if (sim) {
      threshold <- cutoff*sqrt(2*stats::qchisq(uniform, df)/df)
      hits <- numeric(G)
      false_positive <- logical(G)
      for (j in seq_along(difference)) {
        contrast <- normals[, pairs[1L, j]] - normals[, pairs[2L, j]] +
          sqrt(n)*difference[j]
        rejection <- abs(contrast) > threshold
        if (false[j]) {
          hits <- hits + rejection
        } else {
          false_positive <- false_positive | rejection
        }
      }
      outcomes <- cbind(
        hits == sum(false), hits > 0, hits/sum(false),
        false_positive
      )
      value <- colMeans(outcomes)
      se <- apply(outcomes, 2L, stats::sd)/sqrt(G)
      return(c(
        stats::setNames(value, labels),
        stats::setNames(se, paste0(labels, "_mc_se"))
      ))
    }
    delta <- sqrt(n/2)*abs(difference[false][1L])
    marginal <- .nc_t_power(cutoff, df, delta, two_sided = TRUE)
    if (a == 2L) return(stats::setNames(c(rep(marginal, 3), 0), labels))
    .paired_levels_quadrature(sqrt(2)*cutoff, df, sqrt(2)*delta, marginal)
  }
  n <- if (is.null(specified_n_per_group)) {
    as.double(.design_power_size(function(n) evaluate(n)[[criterion]],
      desired_power, max_n,
      sequential = sim
    ))
  } else {
    .dmar_check_count(specified_n_per_group, "specified_n_per_group",
      min = 2L
    )
  }
  attained <- evaluate(n)
  values <- c(n, a*as.double(n), attained[[criterion]], attained, if (sim) G)
  terms <- c(
    if (is.null(specified_n_per_group)) "necessary_n_per_group" else
      "specified_n_per_group", "total_N", "actual_power",
    names(attained),
    if (sim) "G"
  )
  out <- data.frame(term = terms, value = unname(values))
  attr(out, "planning_method") <- method
  attr(out, "test") <- procedure
  attr(out, "power_criterion") <- criterion
  .as_dmar_tbl(out, subclass = "dmar_ss_power")
}

# Condition on the two low means and on the common mean square. The
# independently sampled high means then have matching rejection probabilities.
.paired_levels_quadrature <- function(mult, df, delta, marginal) {
  rule <- .gauss_legendre(48L)
  nodes <- function(lower, upper) {
    half <- (upper - lower)/2
    list(x = lower + half*(1 + rule$x), w = half*rule$w)
  }
  center <- nodes(-8, 8)
  center$w <- center$w*stats::dnorm(center$x)
  # Integrate over the scale sqrt(MS/sigma^2) using its chi density.
  scale <- nodes(
    sqrt(stats::qchisq(1e-11, df)/df),
    sqrt(stats::qchisq(1e-11, df, lower.tail = FALSE)/df)
  )
  scale$w <- scale$w*stats::dchisq(df*scale$x^2, df)*(2*df*scale$x)
  by_scale <- vapply(mult*scale$x, function(threshold) {
    # Orthogonal coordinates of the two low means are independent N(0,1).
    # Split the half-normal separation where the two rejection regions meet.
    cut <- min(8, sqrt(2)*threshold)
    integrate_part <- function(lower, upper) {
      if (lower == upper) return(c(0, 0))
      v <- nodes(lower, upper)
      weight <- outer(center$w, v$w*2*stats::dnorm(v$x))
      low <- outer(center$x, v$x, "-")/sqrt(2)
      high <- outer(center$x, v$x, "+")/sqrt(2)
      middle <- stats::pnorm(high - threshold - delta) -
        stats::pnorm(low + threshold - delta)
      reject_all <- stats::pnorm(low - threshold - delta) +
        stats::pnorm(high + threshold - delta, lower.tail = FALSE) +
        pmax(0, middle)
      c(sum(weight*reject_all^2), sum(weight*pmax(0, -middle)^2))
    }
    integrate_part(0, cut) + integrate_part(cut, 8)
  }, numeric(2L))
  true_fwe <- 1 - (1 - 2*stats::pnorm(mult*scale$x/sqrt(2),
                     lower.tail = FALSE
                   ))^2
  c(
    complete = sum(scale$w*by_scale[1, ]),
    minimal = 1 - sum(scale$w*by_scale[2, ]),
    proportional = marginal, true_familywise_error = sum(scale$w*true_fwe)
  )
}
