#' Sample Size for a Test of Two Independent Proportions
#'
#' @description Plan equal-sized independent groups using the normal
#'   approximation of \code{stats::power.prop.test()}. The null test
#'   pools the two proportions and the alternative uses the two separate
#'   binomial variances. No continuity correction is applied.
#' @param p_1,p_2 Planning event probabilities in groups 1 and 2.
#' @param desired_power Desired probability of rejecting the null.
#' @param alpha_level Significance level.
#' @param alternative A two-sided test, or a one-sided test in the
#'   direction of the specified difference.
#' @param strict For a two-sided test, include rejection in the opposite
#'   tail in its power. The default follows \code{stats::power.prop.test}.
#' @return A fitted table reporting the integer sample size per group,
#'   total sample size, and attained power at that size.
#' @details For nondegenerate probabilities the equality null also
#'   corresponds to a risk ratio or odds ratio of one.
#'   \code{\link{power_fisher_exact}} evaluates power for Fisher's
#'   conditional test at a specified design.
#' @examples
#' ss_power_prop(0.25, 0.40)
#' @export
ss_power_prop <- function(p_1, p_2, desired_power = 0.80,
                          alpha_level = 0.05,
                          alternative = c("two_sided", "one_sided"),
                          strict = FALSE) {
  alternative <- match.arg(alternative)
  .dmar_check_flag(strict, "strict")
  .dmar_check_alpha_level(alpha_level)
  .dmar_check_desired_power(desired_power)
  .independent_probabilities(p_1, p_2, interior = TRUE)
  if (p_1 == p_2) {
    .dmar_refuse_argument("The power alternative needs distinct probabilities.",
                          arg = c("p_1", "p_2"))
  }
  alt <- if (alternative == "two_sided") "two.sided" else "one.sided"
  power <- function(n) {
    stats::power.prop.test(n = n, p1 = p_1, p2 = p_2, sig.level = alpha_level,
                           alternative = alt, strict = strict)$power
  }
  # The integer search also covers alternatives meeting the target
  # at n = 1, before the root bracket used in power.prop.test().
  n <- .integer_power_plan(power, desired_power)
  .as_dmar_tbl(data.frame(
    term = c("necessary_n_per_group", "total_N", "actual_power", "p_1",
             "p_2", "alpha_level", "desired_power"),
    value = c(n, 2*n, power(n), p_1, p_2, alpha_level, desired_power)
  ), subclass = "dmar_ss_power")
}

#' AIPE and Equivalence Planning for an Independent Risk Difference
#'
#' @description Find the first equal allocation whose attainable
#'   Newcombe interval meets the specified interval-width or equivalence
#'   criterion. Each group count follows its own binomial distribution.
#' @inheritParams ss_power_prop
#' @inheritParams risk_difference
#' @param prop_diff_lower,prop_diff_upper Positive margin distances on
#'   the difference scale at most one. One supplies the distance for both
#'   sides for equivalence planning. With a one-sided hypothesis, specify
#'   the matching distance.
#' @param width Target full interval width on the risk-difference scale.
#' @param assurance With \code{NULL}, require mean width at most
#'   \code{width}. A probability strictly between one half and one requires
#'   that chance of obtaining a
#'   full width at most \code{width}.
#' @param hypothesis For power, require both margins (equivalence), only
#'   the lower (noninferiority), or only the upper (nonsuperiority).
#' @param max_n_per_group Largest equal group size to search.
#' @details The calculation sums the independent binomial probabilities
#'   of the pairs of event counts. It starts at one observation per group
#'   and checks each integer through the first attainment, allowing for
#'   discreteness. This can take time for narrow targets.
#'   Equivalence power is the probability the interval at level
#'   \eqn{1-2\alpha} lies strictly within both prespecified margins.
#'   The binomial model probabilities and nominal interval are distinct:
#'   exact summation of the design probabilities does not make the
#'   Newcombe interval an exact-coverage procedure.
#' @return A fitted table with necessary per-group and total sample size,
#'   plus the attained mean width, width probability, or equivalence power.
#' @examples
#' ss_aipe_prop_diff(0.25, 0.40, width = 0.40)
#' ss_power_equivalence_prop(.35, .35, prop_diff_upper = .20)
#' @export
ss_aipe_prop_diff <- function(p_1, p_2, width, conf_level = 0.95,
                              assurance = NULL, max_n_per_group = 2000L) {
  .independent_probabilities(p_1, p_2)
  .dmar_check_width(width, "risk difference")
  .dmar_check_conf_level(conf_level)
  .dmar_check_assurance_single(assurance)
  if (!is.null(assurance) &&
        (!is.finite(assurance) || assurance <= 0.5 || assurance >= 1)) {
    .dmar_refuse("Assurance must lie strictly between one half and one.",
                 "assurance_invalid", arg = "assurance")
  }
  what <- if (is.null(assurance)) "expected_width" else "assurance_attained"
  z <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)
  .plan_binomial_pairs(p_1, p_2, z, width, assurance, what,
                       max_n_per_group, NULL, NULL, conf_level)
}

#' @rdname ss_aipe_prop_diff
#' @export
ss_power_equivalence_prop <- function(p_1, p_2, prop_diff_lower = NULL,
                                      prop_diff_upper = NULL,
                                      desired_power = 0.80,
                                      alpha_level = 0.05,
                                      max_n_per_group = 2000L,
                                      hypothesis = c("equivalence",
                                                     "noninferiority",
                                                     "nonsuperiority")) {
  hypothesis <- match.arg(hypothesis)
  .independent_probabilities(p_1, p_2)
  .dmar_check_desired_power(desired_power)
  .dmar_check_alpha_level(alpha_level)
  if ((hypothesis == "noninferiority" && is.null(prop_diff_lower)) ||
        (hypothesis == "nonsuperiority" && is.null(prop_diff_upper))) {
    .dmar_refuse_argument("Supply the margin for the selected direction.",
                          arg = c("prop_diff_lower", "prop_diff_upper"))
  }
  if (is.null(prop_diff_lower)) prop_diff_lower <- prop_diff_upper
  if (is.null(prop_diff_upper)) prop_diff_upper <- prop_diff_lower
  .prop_diff_margins(prop_diff_lower, prop_diff_upper, alpha_level)
  if (hypothesis == "noninferiority") prop_diff_upper <- Inf
  if (hypothesis == "nonsuperiority") prop_diff_lower <- Inf
  z <- stats::qnorm(alpha_level, lower.tail = FALSE)
  .plan_binomial_pairs(p_1, p_2, z, NULL, desired_power, "actual_power",
                       max_n_per_group, -prop_diff_lower, prop_diff_upper,
                       1 - 2*alpha_level)
}

.independent_probabilities <- function(p_1, p_2, interior = FALSE) {
  for (p in list(p_1, p_2)) {
    if (!is.numeric(p) || length(p) != 1L || !is.finite(p) ||
          p < 0 || p > 1 || (interior && (p == 0 || p == 1))) {
      .dmar_refuse_argument(c("Supply two finite probabilities ",
                              if (interior) "strictly inside (0, 1)." else
                                "in [0, 1]."), arg = c("p_1", "p_2"))
    }
  }
}

.integer_power_plan <- function(power, target, minimum = 1) {
  upper <- minimum
  while (power(upper) < target) {
    if (upper == .Machine$integer.max) {
      .dmar_refuse("The required count exceeds the supported integer range.",
                   "count_invalid", arg = "desired_power")
    }
    upper <- min(2*upper, .Machine$integer.max)
  }
  lower <- minimum
  while (lower < upper) {
    mid <- floor((lower + upper)/2)
    if (power(mid) >= target) upper <- mid else lower <- mid + 1
  }
  lower
}

.plan_binomial_pairs <- function(p1, p2, z, width, target, what, max_n,
                                 lower, upper, level) {
  max_n <- .dmar_check_count(max_n, "max_n_per_group")
  for (n in seq_len(max_n)) {
    outcomes <- 0:n
    p <- outcomes/n
    w1 <- stats::dbinom(outcomes, n, p1)
    w2 <- stats::dbinom(outcomes, n, p2)
    bounds <- .wilson_prop_bounds(p, n, z)
    i <- which(w1 > 0)
    j <- which(w2 > 0)
    # Blocks bound the working memory independently of the proposed N.
    chunk <- max(1, floor(100000/length(j)))
    value <- 0
    for (start in seq(1L, length(i), by = chunk)) {
      a <- i[start:min(length(i), start + chunk - 1L)]
      lo <- sqrt(outer((p[a] - bounds$lower[a])^2,
                       (bounds$upper[j] - p[j])^2, "+"))
      hi <- sqrt(outer((bounds$upper[a] - p[a])^2,
                       (p[j] - bounds$lower[j])^2, "+"))
      measure <- switch(what,
        expected_width = lo + hi,
        assurance_attained = lo + hi <= width,
        actual_power = {
          d <- outer(p[a], p[j], "-")
          (d - lo > lower) & (d + hi < upper)
        }
      )
      value <- value + sum(w1[a]*(measure %*% w2[j]))
    }
    attained <- if (what == "expected_width") {
      value <= width
    } else {
      value >= target
    }
    if (attained) {
      result <- c(necessary_n_per_group = n, total_N = 2*n,
                  p_1 = p1, p_2 = p2)
      if (what == "actual_power") {
        result <- c(result, actual_power = value, desired_power = target,
                    prop_diff_lower = lower, prop_diff_upper = upper)
        family <- "dmar_ss_power"
      } else {
        result <- c(result, width = width, assurance = target)
        result[[what]] <- value
        family <- "dmar_ss_aipe"
      }
      out <- data.frame(term = names(result), value = unname(result))
      return(.as_dmar_tbl(out, conf_level = level, subclass = family))
    }
  }
  .dmar_refuse(c("No equal allocation through ", max_n,
                 " per group met the requested criterion. Check the target ",
                 "and planning probabilities or increase 'max_n_per_group'."),
               "planning_target_unattained", max_n_per_group = max_n)
}

#' Sample Size to Detect Cramer's V in an Independence Test
#'
#' @description Plan a Pearson chi-square independence test using its
#'   large-sample noncentral chi-square reference.
#' @param V Positive population Cramer's V under the alternative, at
#'   most one. For a two-by-two table this is the magnitude of phi.
#' @param n_rows,n_columns Numbers of row and column categories.
#' @inheritParams ss_power_prop
#' @return A fitted table with total sample size, achieved power and
#'   degrees of freedom. Sparse expected cell counts can make the
#'   planned chi-square approximation poor.
#' @examples
#' ss_power_cramers_V(.2, n_rows = 3, n_columns = 2)
#' @export
ss_power_cramers_V <- function(V, n_rows = 2L, n_columns = 2L,
                               desired_power = 0.80, alpha_level = 0.05) {
  .dmar_check_desired_power(desired_power)
  .dmar_check_alpha_level(alpha_level)
  r <- as.double(.dmar_check_count(n_rows, "n_rows", min = 2L))
  c <- as.double(.dmar_check_count(n_columns, "n_columns", min = 2L))
  if (!is.numeric(V) || length(V) != 1L || !is.finite(V) || V <= 0 || V > 1) {
    .dmar_refuse_argument("Give a population V in (0, 1].", arg = "V")
  }
  df <- (r - 1)*(c - 1)
  critical <- stats::qchisq(alpha_level, df, lower.tail = FALSE)
  power <- function(n) {
    stats::pchisq(critical, df, ncp = n*(min(r, c) - 1)*V^2, lower.tail = FALSE)
  }
  n <- .integer_power_plan(power, desired_power, minimum = max(r, c))
  .as_dmar_tbl(data.frame(
    term = c("necessary_N", "actual_power", "df", "V", "n_rows", "n_columns",
             "alpha_level", "desired_power"),
    value = c(n, power(n), df, V, r, c, alpha_level, desired_power)
  ), subclass = "dmar_ss_power")
}
