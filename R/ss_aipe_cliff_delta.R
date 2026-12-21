# Sample size for AIPE on Cliff's delta.
#' Sample Size for AIPE on Cliff's \eqn{\delta}
#'
#' Determines the sample size needed for the confidence interval on
#' Cliff's (1993) \eqn{\delta} (and equivalently Vargha--Delaney's
#' \eqn{A = (\delta + 1) / 2}) to have a desired width, using the
#' maximum-variance bound on \eqn{\hat\delta} (Feng & Cliff, 2004,
#' Equation 6, p. 324).
#'
#' @param true_delta Planning value of the population Cliff's
#'   \eqn{\delta}; numeric scalar in \eqn{(-1, 1)}.
#' @param width Desired full width of the CI on \eqn{\delta}.
#' @param which_width \code{"Full"} (default), \code{"Lower"}, or
#'   \code{"Upper"}.
#' @param conf_level Nominal confidence level. Default \code{0.95}.
#'   A numeric level must be greater than 0 and less than 1.
#' @param ratio Ratio \eqn{n_1 / n_2} of the two group sample sizes.
#'   Default \code{1} (balanced).
#' @param assurance Optional. Probability that the realized CI is no
#'   wider than \code{width}.
#'
#' @param assurance_event Required with \code{assurance}. Use \code{"joint"}
#'   for the probability of returning an interval within the target width in
#'   an attempted study, or \code{"conditional"} for that probability given
#'   an interval can be calculated. Both are reported at the selected design.
#' @param G Number of simulated studies per assurance design.
#' @param seed Optional seed for assurance planning.
#' @param candidate_sizes Optional vector of smaller-group sample sizes for
#'   assurance planning. DMAR checks these in increasing order. By default it
#'   brackets and bisects the simulated crossing. Monte Carlo sampling and
#'   discrete widths can make estimated probabilities nonmonotonic.
#' @details Assurance uses two independent normal populations with unit variance
#'   and a location shift corresponding to the requested delta. Each study uses
#'   the analysis interval from \code{\link{cliff_delta}}. Complete separation
#'   counts as an attempt without an interval. The search compares empirical
#'   probabilities to the target. A fresh simulation at the selected design
#'   supplies both probabilities, Monte Carlo intervals and counts; its estimate
#'   can fall below the target. Assurance depends on the score distributions.
#'   Without assurance the maximum-variance bound is used as described below.
#'
#' @return A \code{data.frame} with rows for the recommended group
#'   sample sizes \eqn{n_1, n_2}, the expected CI width, and the inputs
#'   echoed back. Assurance plans instead include the realized mean width and
#'   both probabilities. Attributes retain the search, independent evaluation
#'   and planning event.
#'
#' @template fitted_table_value
#' @details
#' \strong{Maximum-variance bound.} The variance of \eqn{\hat\delta} at a
#' given \eqn{\delta} is largest in the bimodal configuration, where it
#' equals \eqn{(1 - \delta^2)/n_b} with \eqn{n_b} the bimodal group's
#' size; for unequal groups the smaller sample size is used
#' conservatively (Feng & Cliff, 2004, Equation 6 and following text,
#' p. 324):
#' \deqn{\mathrm{Var}(\hat\delta) \;\le\;
#'   \frac{(1 - \delta^2)}{\min(n_1, n_2)}.}
#' Setting the half-width of a Wald-style CI \eqn{z_{1-\alpha/2}
#' \sqrt{\mathrm{Var}(\hat\delta)}} equal to the target half-width and
#' solving gives the recommended per-group sample size. The bound is
#' conservative; the realized CI is generally narrower than the target.
#'
#' \strong{Allocation.} The bound is dominated by \eqn{\min(n_1, n_2)},
#' so balanced allocation (\code{ratio = 1}) is approximately optimal
#' under standard conditions; unbalanced allocations require the larger
#' total \emph{N} to meet the same interval-width target. Each group is given at
#' least two observations, the fewest \code{\link{cliff_delta}} analyzes,
#' so a wide target width with a planning value near \eqn{\pm 1}, for
#' which the bound asks for one observation per group, gives two; such a
#' plan can still yield completely separated samples, for which the
#' interval is degenerate (see \code{\link{cliff_delta}}).
#'
#' @references
#' Cliff, N. (1993). Dominance statistics: Ordinal analyses to answer
#'   ordinal questions. \emph{Psychological Bulletin, 114}(3), 494--509.
#'   \doi{10.1037/0033-2909.114.3.494}
#'
#' Feng, D., & Cliff, N. (2004). Monte Carlo evaluation of ordinal d with
#'   improved confidence interval. \emph{Journal of Modern Applied
#'   Statistical Methods, 3}(2), 322--332. \doi{10.22237/jmasm/1099267560}
#'
#' Vargha, A., & Delaney, H. D. (2000). A critique and improvement of
#'   the CL common language effect size statistics of McGraw and Wong.
#'   \emph{Journal of Educational and Behavioral Statistics, 25}(2),
#'   101--132. \doi{10.3102/10769986025002101}
#'
#' @seealso \code{\link{cliff_delta}}, \code{\link{ss_aipe_partial_r}},
#'   \code{\link{ss_aipe_semipartial_r}}
#'
#' @examples
#' # 1. Plan a balanced design so the 95% CI on delta has full width
#' #        <= 0.20 when anticipating delta = 0.30.
#' ss_aipe_cliff_delta(true_delta = 0.30, width = 0.20)
#'
#' # 2. Unbalanced: twice as many in group 1.
#' ss_aipe_cliff_delta(true_delta = 0.30, width = 0.20, ratio = 2)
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

ss_aipe_cliff_delta <- function(true_delta, width,
                                which_width = c("Full", "Lower", "Upper"),
                                conf_level = 0.95,
                                ratio = 1,
                                assurance = NULL, assurance_event = NULL,
                                G = 1000L, candidate_sizes = NULL,
                                seed = NULL) {
  if (!missing(which_width)) {
    .dmar_check_method(which_width, "which_width")
  }
  .dmar_check_conf_level(conf_level)
  if (!missing(width)) .dmar_check_width(width)
  .dmar_check_assurance_single(assurance)
  which_width <- match.arg(which_width)
  if (!is.null(assurance) && is.null(assurance_event)) {
    .dmar_refuse_argument(
      base::c(
        "Choose 'assurance_event' as 'conditional' or 'joint' for ",
        "assurance planning."
      ),
      arg = "assurance_event"
    )
  }
  if (is.null(assurance) && (!is.null(assurance_event) || !is.null(
    candidate_sizes
  ))) {
    .dmar_refuse_argument(
      "An assurance event or candidate sizes require a target 'assurance'.",
      arg = "assurance"
    )
  }
  if (!is.numeric(true_delta) || length(true_delta) != 1L ||
        !is.finite(true_delta) || abs(true_delta) >= 1) {
    .dmar_refuse_argument(
      "'true_delta' must be a single value in (-1, 1).",
      arg = "true_delta"
    )
  }
  if (!is.numeric(width) || length(width) != 1L || width <= 0) {
    .dmar_refuse_argument(
      "'width' must be a single positive number.",
      arg = "width"
    )
  }
  if (!is.numeric(ratio) || length(ratio) != 1L || !is.finite(ratio) || ratio <=
        0) {
    .dmar_refuse_argument(
      "'ratio' (n_1 / n_2) must be positive.",
      arg = "ratio"
    )
  }
  if (conf_level <= 0 || conf_level >= 1) {
    .dmar_refuse_argument("'conf_level' must be in (0, 1).", arg = "conf_level")
  }

  half_width <- if (which_width == "Full") width/2 else width
  z_alpha <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)

  # The maximum-variance bound (Feng & Cliff, 2004, Eq. 6):
  # Var(delta) <= (1 - delta^2)/min(n_1, n_2).
  # Setting z_alpha sqrt(Var) <=
  #   half_width gives min(n_1, n_2) >= z_alpha^2 (1 - delta^2) / half_width^2.
  # cliff_delta() analyzes no fewer than two observations per group, so
  # the smaller group has at least two.
  n_min <- max(2, ceiling((z_alpha^2)*(1 - true_delta^2)/(half_width^2)))
  if (ratio >= 1) {
    n_2 <- n_min
    n_1 <- ceiling(n_min*ratio)
  } else {
    n_1 <- n_min
    n_2 <- ceiling(n_min/ratio)
  }

  if (!is.null(assurance)) {
    if (assurance <= 0 || assurance >= 1) {
      .dmar_refuse_argument(
        "'assurance' must lie strictly between zero and one.",
        arg = "assurance"
      )
    }
    event <- match.arg(assurance_event, c("conditional", "joint"))
    G <- .dmar_check_count(G, "G", min = 2L)
    .dmar_local_seed(seed)
    return(.cliff_assurance_plan(
      true_delta, width, which_width, conf_level,
      ratio, assurance, event, G, candidate_sizes, n_min
    ))
  }

  expected_w <- 2*z_alpha*sqrt((1 - true_delta^2)/min(n_1, n_2))

  out <- data.frame(
    term = c(
      "n_1", "n_2", "necessary_N", "expected_width",
      "true_delta", "ratio", "width", "conf_level"
    ),
    value = c(
      n_1, n_2, n_1 + n_2, expected_w,
      true_delta, ratio, width, conf_level
    ),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  .as_dmar_tbl(out, conf_level = conf_level, subclass = "dmar_ss_aipe")
}

.cliff_events <- function(usable, success, covered, conf_level) {
  den <- c(sum(usable), length(usable))
  result <- data.frame(
    event = rep(c("conditional", "joint"), 2L),
    outcome = rep(c("width", "coverage"), each = 2L),
    numerator = rep(c(
      sum(usable & success, na.rm = TRUE),
      sum(usable & covered, na.rm = TRUE)
    ), each = 2L),
    denominator = rep(den, 2L)
  )
  result$probability <- result$mc_lower <- result$mc_upper <- NA_real_
  for (i in which(result$denominator > 0)) {
    n <- result$denominator[i]
    x <- result$numerator[i]
    result$probability[i] <- x/n
    ci <- stats::binom.test(x, n, conf.level = conf_level)$conf.int
    result$mc_lower[i] <- ci[1L]
    result$mc_upper[i] <- ci[2L]
  }
  result
}

.cliff_assurance_plan <- function(delta, width, side, level, ratio, target,
                                  event, G, candidate_sizes, upper) {
  shift <- sqrt(2)*stats::qnorm((1 + delta)/2)
  run <- function(n) {
    sizes <- ceiling(n*c(max(ratio, 1), max(1/ratio, 1)))
    if (any(!is.finite(sizes)) || any(sizes > .Machine$integer.max)) {
      .dmar_refuse_argument(
        "The planned sample size exceeds the supported range.",
        arg = "width"
      )
    }
    study <- replicate(G, {
      v <- .cliff_components(
        stats::rnorm(sizes[1L], shift),
        stats::rnorm(sizes[2L]), level
      )
      w <- switch(side,
        Full = v["upper"] - v["lower"],
        Lower = v["estimate"] - v["lower"],
        Upper = v["upper"] - v["estimate"]
      )
      c(
        width = unname(w), usable = abs(v[["estimate"]]) < 1 && v[[
          "p_tied"
        ]] < 1,
        covered = v[["lower"]] <= delta && delta <= v[["upper"]]
      )
    })
    ok <- as.logical(study["usable", ])
    events <- .cliff_events(
      ok, study["width", ] <= width,
      study["covered", ] == 1, level
    )
    list(
      sizes = sizes, attempted = G, usable = sum(ok), failed = sum(!ok),
      events = events, mean_width = if (any(ok)) mean(study[
        "width",
        ok
      ]) else NA_real_
    )
  }
  history <- new.env(parent = emptyenv())
  history$rows <- list()
  passes <- function(n) {
    val <- run(n)
    p <- val$events$probability[val$events$event ==
                                  event & val$events$outcome == "width"]
    history$rows[[length(history$rows) + 1L]] <- data.frame(
      smaller_n = n,
      n_1 = val$sizes[1L], n_2 = val$sizes[2L], usable = val$usable,
      conditional = val$events$probability[1L], joint = val$events$probability[
        2L
      ]
    )
    isTRUE(p >= target)
  }
  if (is.null(candidate_sizes)) {
    lo <- 1
    hi <- 2
    if (!passes(hi)) {
      lo <- hi
      hi <- max(3, upper)
      while (!passes(hi)) {
        lo <- hi
        hi <- 2*hi
      }
      while (hi - lo > 1) {
        mid <- floor(lo + (hi - lo)/2)
        if (passes(mid)) hi <- mid else lo <- mid
      }
    }
    n <- hi
  } else {
    if (!is.numeric(candidate_sizes) || !length(candidate_sizes) ||
      any(!is.finite(candidate_sizes) | candidate_sizes != floor(
        candidate_sizes
      ) |
        candidate_sizes < 2)) {
      .dmar_refuse_argument(
        "Each candidate size must be a whole number of at least two.",
        arg = "candidate_sizes"
      )
    }
    n <- NA_real_
    for (candidate in sort(unique(candidate_sizes))) {
      if (passes(candidate)) {
        n <- candidate
        break
      }
    }
    if (is.na(n)) {
      .dmar_refuse("No candidate met the selected assurance target.",
        "assurance_unattained",
        search = do.call(rbind, history$rows)
      )
    }
  }
  check <- run(n)
  values <- c(
    n_1 = check$sizes[1L], n_2 = check$sizes[2L],
    necessary_N = sum(check$sizes), mean_width_usable = check$mean_width,
    conditional_probability = check$events$probability[1L],
    joint_probability = check$events$probability[2L],
    true_delta = delta, ratio = ratio, width = width, conf_level = level,
    assurance = target
  )
  out <- data.frame(term = names(values), value = unname(values))
  attr(out, "assurance_event") <- event
  attr(out, "search") <- do.call(rbind, history$rows)
  attr(out, "evaluation") <- check
  .as_dmar_tbl(out, conf_level = level, subclass = "dmar_ss_aipe")
}
