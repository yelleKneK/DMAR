#' Plan a Two-Sample Rank-Sum Test From Cliff's Delta
#'
#' Estimate power under an equal-variance normal location shift for two
#' independent groups. Delta alone does not determine power for arbitrary
#' distributions. This design assumes continuous scores without ties.
#' @param true_delta Population dominance probability difference in (-1, 1).
#' @param candidate_sizes Possible group-one sizes, checked in ascending order.
#'   Supply these to plan a sample size, or give \code{specified_N} to check
#'   one design.
#' @param specified_N Optional vector of two integer group sizes for evaluation.
#' @param ratio Ratio of first- to second-group size for planning. The second
#'   group size is rounded upward.
#' @param desired_power Target rejection probability in the grid search.
#' @param alpha_level Significance level of the rank-sum test.
#' @param alternative Two-sided, greater or less dominance in group one.
#' @param G Number of simulated studies per design. Default 1000.
#' @param seed Optional simulation seed. A supplied seed preserves the caller's
#'   random-number state.
#' @details Each simulated sample is tested using the large-sample normal
#'   rank-sum test, without continuity correction. In small samples the actual
#'   null rejection probability differs from its nominal level. The search
#'   selects the first candidate meeting the simulated target and independently
#'   evaluates its power on fresh draws. It reports a binomial Monte Carlo
#'   interval for that evaluation.
#' @return A planning table with group sizes, observed power and Monte Carlo
#'   limits. The search attribute retains all evaluated search candidates.
#' @examples
#' ss_power_cliff_delta(.4, specified_N = c(30, 40), G = 100, seed = 41)
#' @export
ss_power_cliff_delta <- function(true_delta, candidate_sizes = NULL,
                                 specified_N = NULL, ratio = 1, desired_power =
                                   0.85,
                                 alpha_level = 0.05, alternative = "two.sided",
                                 G = 1000L, seed = NULL) {
  .dmar_check_alpha_level(alpha_level)
  .dmar_check_desired_power(desired_power)
  .dmar_check_method(alternative, "alternative")
  alternative <- match.arg(alternative, c("two.sided", "greater", "less"))
  G <- .dmar_check_count(G, "G", min = 2L)
  if (!is.numeric(true_delta) || length(true_delta) != 1L ||
        !is.finite(true_delta) || abs(true_delta) >= 1) {
    .dmar_refuse_argument(
      "Population delta must lie strictly between -1 and 1.",
      arg = "true_delta"
    )
  }
  if (is.null(candidate_sizes) == is.null(specified_N)) {
    .dmar_refuse_argument(
      "Supply candidate group-one sizes or one pair of group sizes.",
      arg = c("candidate_sizes", "specified_N")
    )
  }
  if (!is.numeric(ratio) || length(ratio) != 1L || !is.finite(ratio) || ratio <=
        0) {
    .dmar_refuse_argument("The allocation ratio must be positive.",
      arg = "ratio"
    )
  }
  if (!is.null(specified_N) && !missing(ratio)) {
    .dmar_refuse_argument(
      "The two specified sample sizes determine their allocation.",
      arg = "ratio"
    )
  }
  sizes <- if (is.null(specified_N)) candidate_sizes else specified_N
  if (!is.numeric(sizes) || length(sizes) == 0L ||
    any(!is.finite(sizes) | sizes != floor(sizes) | sizes < 2 |
          sizes > .Machine$integer.max) || !is.null(specified_N) && length(
    sizes
  ) != 2L) {
    .dmar_refuse_argument(
      "Each group requires an integer size of at least two.",
      arg = c("candidate_sizes", "specified_N")
    )
  }
  shift <- sqrt(2)*stats::qnorm((1 + true_delta)/2)
  crit <- stats::qnorm(alpha_level/if (alternative == "two.sided") 2 else 1,
    lower.tail = FALSE
  )
  .dmar_local_seed(seed)
  at <- function(n, m) {
    if (m < 2 || !is.finite(m) || n + m > .Machine$integer.max) {
      .dmar_refuse_argument(
        "The allocation must give two supported group sizes.",
        arg = "ratio"
      )
    }
    wins <- replicate(G, {
      x <- stats::rnorm(n, shift)
      r <- rank(c(x, stats::rnorm(m)))[seq_len(n)]
      U <- sum(r) - n*(n + 1)/2
      z <- (U - n*m/2)/sqrt(n*m*(n + m + 1)/12)
      switch(alternative,
        greater = z >= crit,
        less = z <= -crit,
        two.sided = abs(z) >= crit
      )
    })
    data.frame(
      n_1 = n, n_2 = m, attempted = G, rejected = sum(wins),
      actual_power = mean(wins)
    )
  }
  history <- NULL
  if (is.null(specified_N)) {
    for (n in sort(unique(candidate_sizes))) {
      d <- at(as.double(n), ceiling(n/ratio))
      history <- rbind(history, d)
      if (d$actual_power >= desired_power) break
    }
    if (d$actual_power < desired_power) {
      .dmar_refuse("No candidate attained the target rejection rate.",
        "power_unattained",
        search = history
      )
    }
    specified_N <- c(d$n_1, d$n_2)
  }
  d <- at(as.double(specified_N[1L]), as.double(specified_N[2L]))
  bounds <- stats::binom.test(d$rejected, G)$conf.int
  values <- c(
    N = sum(specified_N), n_1 = d$n_1, n_2 = d$n_2,
    actual_power = d$actual_power, mc_lower = bounds[1L], mc_upper = bounds[2L],
    G = G, rejected = d$rejected, true_delta = true_delta,
    alpha_level = alpha_level
  )
  out <- data.frame(term = names(values), value = unname(values))
  attr(out, "search") <- history
  attr(out, "alternative") <- alternative
  .as_dmar_tbl(out, subclass = "dmar_ss_power")
}
