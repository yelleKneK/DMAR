#' Kendall's Coefficient of Concordance
#'
#' Measures how closely a fixed panel of raters ranks the same targets.
#' The coefficient uses within-rater midranks and accounts for ties.
#'
#' @param ratings A matrix or data frame with one target per row and one
#'   rater per column. Supply numeric scores or ordered-factor columns,
#'   with higher values pointing in a common direction. Rows with any
#'   missing rating are omitted for all raters. At least two complete
#'   targets and two raters are required.
#' @param test_method The default \code{"chi_square"} uses the approximate
#'   Friedman test. Set \code{"permutation"} to independently shuffle the
#'   target labels within raters. The permutation test conditions on each
#'   rater's scores and tests independent, exchangeable rankings.
#' @param R Number of Monte Carlo permutations; default 10000.
#' @param ci_method The default \code{"none"} returns the coefficient and
#'   test. Select \code{"percentile"} for a pointwise confidence interval
#'   under independent sampling of targets with these raters fixed.
#' @param conf_level Confidence level. The default is 0.95.
#' @param B Number of bootstrap samples for the percentile interval. The
#'   default is 1000. See \code{\link{dmar_bootstrap}} for count rules.
#' @param seed Optional integer seed for resampling. A supplied seed
#'   restores the caller's random-number state on return. Each resampling
#'   calculation starts at the supplied seed.
#'
#' @details Within each rater's column, replace ties by their average
#' rank and center ranks at \eqn{(n+1)/2}. For centered ranks
#' \eqn{r_{ij}} on \eqn{n} targets and \eqn{m} raters,
#' \deqn{W = \frac{\sum_i (\sum_j r_{ij})^2}
#'                {m \sum_i \sum_j r_{ij}^2}.}
#' The denominator uses the dispersion of the actual midranks and thus
#' includes the usual tie correction. Concordance is undefined when
#' every rater gives every target an identical score within that rater.
#' A rater with some ties, including a constant rater in a mixed panel,
#' is retained. The test statistic is \eqn{m(n-1)W} with \eqn{n-1}
#' degrees of freedom for the chi-square approximation. That approximation
#' can be conservative with few raters (Legendre, 2005). The permutation
#' p-value includes the observed ranking in its numerator and denominator.
#'
#' The bootstrap samples whole rows with replacement and reranks each
#' rater's scores in each sample. Its interval concerns the population
#' of targets represented by those rows. Resamples with no within-rater
#' variation are counted and dropped. The recorded bootstrap status
#' indicates whether enough usable resamples remained for an interval.
#'
#' @return A \code{dmar_tbl} giving \code{kendall_w}, the Friedman
#'   statistic \code{chi_square}, \code{df}, \code{p_value}, the input
#'   and complete target counts, rater count, interval limits, and the
#'   permutation and usable bootstrap counts when requested. The
#'   \code{test_method} and \code{ci_method} attributes record the choices.
#' @template fitted_table_value
#'
#' @references
#' Kendall, M. G., & Babington Smith, B. (1939). The problem of m rankings.
#' \emph{The Annals of Mathematical Statistics, 10}, 275--287.
#' \doi{10.1214/aoms/1177732186}
#'
#' Legendre, P. (2005). Species associations: The Kendall coefficient of
#' concordance revisited. \emph{Journal of Agricultural, Biological, and
#' Environmental Statistics, 10}, 226--245. \doi{10.1198/108571105X46642}
#'
#' @seealso \code{\link[stats]{friedman.test}}, \code{\link{krippendorff_alpha}}
#' @examples
#' ratings <- cbind(c(1, 1, 3, 4, 5), c(1, 2, 2, 5, 4), 1:5)
#' kendall_w(ratings)
#' kendall_w(ratings, test_method = "permutation", R = 499, seed = 17)
#' @export
kendall_w <- function(ratings, test_method = c("chi_square", "permutation"),
                      ci_method = c("none", "percentile"), conf_level = 0.95,
                      R = 10000L, B = 1000L, seed = NULL) {
  if (!missing(test_method)) .dmar_check_method(test_method, "test_method")
  if (!missing(ci_method)) .dmar_check_method(ci_method, "ci_method")
  test_method <- match.arg(test_method)
  ci_method <- match.arg(ci_method)
  .dmar_check_conf_level(conf_level)
  .dmar_check_seed(seed)
  if (test_method == "permutation") {
    R <- .dmar_check_count(R, "R")
  } else if (!missing(R)) {
    .dmar_refuse_argument("Set 'test_method = \"permutation\"' to use 'R'.",
      arg = "R"
    )
  }
  tail <- (1 - conf_level)/2
  if (ci_method == "percentile") {
    B <- .dmar_check_B(B, tail = tail, conf_level = conf_level)
  } else if (!missing(B)) {
    .dmar_refuse_argument("Set 'ci_method = \"percentile\"' to use 'B'.",
      arg = "B"
    )
  }
  if (!is.matrix(ratings) && !is.data.frame(ratings)) {
    .dmar_refuse_argument("Supply a targets-by-raters matrix or data frame.",
      arg = "ratings"
    )
  }
  if (ncol(ratings) < 2L || nrow(ratings) < 2L) {
    .dmar_refuse_argument("At least two targets and two raters are required.",
      arg = "ratings"
    )
  }
  data <- as.data.frame(ratings)
  valid_column <- function(x) {
    if (is.ordered(x)) return(TRUE)
    is.numeric(x) && !is.object(x) && !is.complex(x) && is.null(dim(x)) &&
      !any(is.infinite(x))
  }
  if (!all(vapply(data, valid_column, logical(1)))) {
    .dmar_refuse_argument(c(
      "Each rater must have finite numeric or ",
      "ordered-factor scores, with optional missing values."
    ), arg = "ratings")
  }
  data[] <- lapply(data, as.numeric)
  n_input <- nrow(data)
  data <- as.matrix(data[stats::complete.cases(data), , drop = FALSE])
  n <- nrow(data)
  m <- ncol(data)
  if (n < 2) {
    .dmar_refuse_argument("At least two complete targets are required.",
      arg = "ratings"
    )
  }
  centered_ranks <- function(data) {
    apply(data, 2, rank, ties.method = "average") - (n + 1)/2
  }
  ranks <- centered_ranks(data)
  denominator <- m*sum(ranks^2)
  if (denominator == 0) {
    .dmar_refuse_argument("Every rater is constant, so W is undefined.",
      arg = "ratings"
    )
  }
  observed <- sum(rowSums(ranks)^2)
  W <- observed/denominator
  statistic <- m*(n - 1)*W
  p_value <- stats::pchisq(statistic, df = n - 1, lower.tail = FALSE)
  if (test_method == "permutation") {
    .dmar_local_seed(seed)
    at_least <- 0
    for (i in seq_len(R)) {
      # Fix the first ranking. The remaining raters' independent relabelings
      # generate the same joint null as relabeling all columns.
      total <- ranks[, 1]
      for (j in seq.int(2L, m)) total <- total + ranks[sample.int(n), j]
      at_least <- at_least + (sum(total^2) >= observed)
    }
    p_value <- (at_least + 1)/(as.double(R) + 1)
  }
  verdict <- NULL
  limits <- c(NA_real_, NA_real_)
  used <- NA_integer_
  level <- NULL
  if (ci_method == "percentile") {
    # With a seed, requesting a permutation test leaves the interval fixed.
    .dmar_local_seed(seed)
    draws <- replicate(B, {
      rows <- sample.int(n, replace = TRUE)
      sample <- centered_ranks(data[rows, , drop = FALSE])
      scale <- m*sum(sample^2)
      if (scale > 0) sum(rowSums(sample)^2)/scale else NA_real_
    })
    kept <- draws[is.finite(draws)]
    used <- length(kept)
    verdict <- .dmar_boot_settle(B, used,
      tail = tail, conf_level = conf_level,
      fun = "kendall_w", quantity = "Kendall's W",
      dropped_because = "left every rater constant in the resample"
    )
    if (verdict[["formed"]]) {
      limits <- stats::quantile(kept, c(tail, 1 - tail), names = FALSE)
      level <- conf_level
    }
  }
  values <- c(
    kendall_w = W, chi_square = statistic, df = n - 1,
    p_value = p_value, n_input = n_input, n_targets = n, n_raters = m,
    ci_lower = limits[1], ci_upper = limits[2],
    R = if (test_method == "permutation") R else NA_real_, B_used = used
  )
  out <- data.frame(term = names(values), value = unname(values))
  attr(out, "test_method") <- test_method
  attr(out, "ci_method") <- ci_method
  out <- .as_dmar_tbl(out, conf_level = level, p_terms = "p_value")
  if (!is.null(verdict)) out <- .dmar_boot_attrs(out, verdict)
  out
}
