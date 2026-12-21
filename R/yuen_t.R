#' Yuen's Test and Confidence Intervals for Trimmed Means
#'
#' \code{yuen_t()} compares the trimmed means of two independent groups.
#' \code{ci_trimmed_mean()} estimates one trimmed mean, or the difference
#' between two independently sampled trimmed means. Both accept unequal
#' amounts of trimming from the lower and upper tails.
#'
#' @param x,y Numeric vectors of independent observations. Missing values
#'   are omitted separately in each group. Omit \code{y} from
#'   \code{ci_trimmed_mean()} for a one-sample interval.
#' @param trim A single proportion to remove from each tail (default
#'   \code{0.20}), or two proportions in lower, upper order. A named pair
#'   can identify the tails by \code{lower} and \code{upper}. Proportions
#'   must be nonnegative and sum to less than one across the two tails.
#' @param null_mean_diff Null difference between the population trimmed
#'   means, in the direction \code{x} minus \code{y}. Default zero.
#' @param alternative One of \code{"two_sided"}, \code{"less"}, or
#'   \code{"greater"}. A one-sided test returns the corresponding
#'   one-sided confidence bound.
#' @param conf_level Confidence level. The default is 0.95.
#'
#' @details Each group removes the floor of its sample size times the
#' requested proportion at each tail. Let \eqn{h} observations remain
#' out of \eqn{n}. Winsorization replaces each trimmed observation by
#' the nearest retained value. With sample Winsorized variance
#' \eqn{s_W^2}, the estimated variance of the trimmed mean is
#' \deqn{v = (n-1)s_W^2 / [h(h-1)].}
#' The one-sample interval uses \eqn{h-1} degrees of freedom. For two
#' independent samples, the standard error is \eqn{\sqrt{v_x+v_y}},
#' with Welch--Satterthwaite degrees of freedom using the retained
#' counts. Zero trimming gives the usual one-sample or Welch interval.
#' The interval is centered on the estimate for any specified null value.
#'
#' Yuen (1974) studied symmetric trimming. Unequal tail proportions use
#' the same Winsorized variance approximation for the mean between the
#' specified population quantiles. These intervals are approximate and
#' assume well-defined trimming quantiles. With heavy trimming or many
#' ties at a cutoff, the approximation can be poor.
#'
#' @return A \code{dmar_tbl} with \code{term} and numeric \code{value}.
#'   Rows give the trimmed mean or its difference, standard error,
#'   degrees of freedom, and interval limits. The test adds its statistic,
#'   null value and p-value. Requested lower, upper, and total trimming
#'   are percentages on the 0 to 100 scale. Each sample also reports its
#'   size, retained size, trimmed mean, observed counts removed, and
#'   actual percentages removed from each tail and in total.
#' @template fitted_table_value
#'
#' @references
#' Tukey, J. W., & McLaughlin, D. H. (1963). Less vulnerable confidence
#' and significance procedures for location based on a single sample:
#' Trimming/Winsorization 1. \emph{Sankhya, Series A, 25}, 331--352.
#'
#' Yuen, K. K. (1974). The two-sample trimmed t for unequal population
#' variances. \emph{Biometrika, 61}, 165--170.
#' \doi{10.1093/biomet/61.1.165}
#'
#' Stigler, S. M. (1973). The asymptotic distribution of the trimmed
#' mean. \emph{The Annals of Statistics, 1}, 472--477.
#'
#' @seealso \code{\link{welch_t}}, \code{\link{smd_trimmed}}
#' @examples
#' x <- c(1, 2, 4, 5, 6, 8, 9, 12, 20, 45)
#' y <- c(0, 1, 1, 2, 5, 5, 6, 7, 10, 12, 20)
#' yuen_t(x, y)
#' ci_trimmed_mean(x, trim = c(lower = 0.10, upper = 0.20))
#' ci_trimmed_mean(x, y, trim = 0)
#' @export
yuen_t <- function(x, y, trim = 0.20, null_mean_diff = 0,
                   alternative = c("two_sided", "less", "greater"),
                   conf_level = 0.95) {
  if (missing(y) || is.null(y)) {
    .dmar_refuse_argument("Supply the independent sample 'y'.", arg = "y")
  }
  if (!is.numeric(null_mean_diff) || length(null_mean_diff) != 1L ||
        !is.null(dim(null_mean_diff)) || !is.finite(null_mean_diff)) {
    .dmar_refuse_argument("'null_mean_diff' must be one finite number.",
      arg = "null_mean_diff"
    )
  }
  .trimmed_mean_result(
    x, y, trim, conf_level, .match_alternative(alternative),
    null_mean_diff
  )
}

#' @rdname yuen_t
#' @export
ci_trimmed_mean <- function(x, y = NULL, trim = 0.20, conf_level = 0.95) {
  .trimmed_mean_result(x, y, trim, conf_level, "two_sided", NULL)
}

.trimmed_mean_group <- function(x, trim, group) {
  if (!is.numeric(x) || is.complex(x) || is.object(x) || !is.null(dim(x)) ||
        any(is.infinite(x))) {
    .dmar_refuse_argument(paste0(
      "'", group, "' must be a finite numeric ",
      "vector with optional missing values."
    ), arg = group)
  }
  x <- sort(x, na.last = NA)
  n <- length(x)
  counts <- floor(n*trim)
  h <- n - sum(counts)
  if (h < 2L) {
    .dmar_refuse_argument(paste0(
      "Group '", group, "' retains ", h,
      " observations after trimming. At least two are needed."
    ), arg = group)
  }
  retained <- x[seq.int(counts[1] + 1, n - counts[2])]
  sd_win <- .winsorized_sd(x, trim[1], trim_upper = trim[2])
  se <- sd_win*sqrt((n - 1)/h/(h - 1))
  estimate <- mean(retained)
  counts <- c(counts, sum(counts))
  names(counts) <- c("lower", "upper", "total")
  stats <- c(
    n = n, n_retained = h, trimmed_mean = estimate,
    stats::setNames(counts, paste0("n_trimmed_", names(counts))),
    stats::setNames(100*counts/n, paste0("percent_trimmed_", names(counts)))
  )
  names(stats) <- paste0(names(stats), "_", group)
  list(estimate = estimate, se = se, df = h - 1, stats = stats)
}

.trimmed_mean_result <- function(x, y, trim, conf_level, alternative, null) {
  .dmar_check_conf_level(conf_level)
  if (!is.numeric(trim) || !is.null(dim(trim)) || !length(trim) %in% 1:2 ||
        any(!is.finite(trim)) || any(trim < 0)) {
    .dmar_refuse_argument("Supply one or two nonnegative finite fractions.",
      arg = "trim"
    )
  }
  if (length(trim) == 2L && !is.null(names(trim))) {
    if (!setequal(names(trim), c("lower", "upper"))) {
      .dmar_refuse_argument("Name the two trim fractions 'lower' and 'upper'.",
        arg = "trim"
      )
    }
    trim <- trim[c("lower", "upper")]
  }
  trim <- rep_len(unname(trim), 2L)
  if (sum(trim) >= 1) {
    .dmar_refuse_argument("The two trim fractions must sum to less than one.",
      arg = "trim"
    )
  }
  gx <- .trimmed_mean_group(x, trim, "x")
  estimate <- gx$estimate
  se <- gx$se
  df <- gx$df
  groups <- gx$stats
  term <- "trimmed_mean"
  if (!is.null(y)) {
    gy <- .trimmed_mean_group(y, trim, "y")
    term <- "trimmed_mean_difference"
    estimate <- estimate - gy$estimate
    groups <- c(groups, gy$stats)
    unit <- max(se, gy$se)
    if (unit > 0) {
      # Scaling cancels in the Welch degrees of freedom and avoids raising
      # very large or very small standard errors to the fourth power.
      shares <- (c(se, gy$se)/unit)^2
      df <- sum(shares)^2/sum(shares^2/c(df, gy$df))
      se <- unit*sqrt(sum(shares))
    }
  }
  if (!is.finite(estimate) || !is.finite(se) || se <= 0) {
    .dmar_refuse_argument(c(
      "The trimmed estimate must be finite and its ",
      "Winsorized standard error must be positive and finite."
    ), arg = "x")
  }
  tail <- 1 - conf_level
  if (alternative == "two_sided") tail <- tail/2
  width <- se*stats::qt(tail, df, lower.tail = FALSE)
  limits <- c(
    if (alternative == "less") -Inf else estimate - width,
    if (alternative == "greater") Inf else estimate + width
  )
  values <- c(stats::setNames(estimate, term),
    se = se, df = df,
    ci_lower = limits[1], ci_upper = limits[2]
  )
  if (!is.null(null)) {
    t_value <- (estimate - null)/se
    p <- switch(alternative,
      two_sided = 2*stats::pt(-abs(t_value), df),
      less = stats::pt(t_value, df),
      greater = stats::pt(t_value, df, lower.tail = FALSE)
    )
    values <- c(values, null_mean_diff = null, t_value = t_value, p_value = p)
  }
  values <- c(values,
    percent_trim_requested_lower = 100*trim[1],
    percent_trim_requested_upper = 100*trim[2],
    percent_trim_requested_total = 100*sum(trim), groups
  )
  out <- data.frame(term = names(values), value = unname(values))
  if (!is.null(null)) attr(out, "alternative") <- alternative
  tails <- .tail_areas(
    if (alternative == "less") 0 else tail,
    if (alternative == "greater") 0 else tail
  )
  .as_dmar_tbl(out, conf_level = conf_level, tail_areas = tails,
    p_terms = if (!is.null(null)) "p_value"
  )
}
