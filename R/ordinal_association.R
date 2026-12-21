#' Goodman--Kruskal Gamma and Directional Somers' D
#'
#' @description Measure concordance of two ordered categorical variables.
#' @param counts A matrix of nonnegative counts, ordered from low to high
#'   along both dimensions. Rows are the predictor and columns the outcome
#'   for Somers' D. Transpose the table to reverse that direction.
#' @param conf_level Nominal confidence level.
#' @details A concordant pair is ordered the same way on both variables.
#'   Gamma divides the excess of concordant over discordant pairs by
#'   the number of pairs untied on both variables. Somers' D instead
#'   divides by the number of pairs untied on the row variable.
#'   Intervals use the multinomial delta method for the ratio and a
#'   hyperbolic arctangent transformation. When the sample has a degenerate
#'   first-order standard error or a boundary estimate, a conservative
#'   interval propagates simultaneous Bonferroni-adjusted exact binomial
#'   cell limits through the pair probabilities. Sparse tables may also
#'   require larger samples for accurate limits.
#' @return A fitted table with interval limits, the coefficient, its
#'   delta-method standard error, and total sample size. Its \code{ci_method}
#'   attribute records the interval construction.
#' @references Goodman, L. A., & Kruskal, W. H. (1954). Measures of
#'   association for cross classifications. \emph{Journal of the
#'   American Statistical Association, 49}, 732--764.
#'
#'   Somers, R. H. (1962). A new asymmetric measure of association for
#'   ordinal variables. \emph{American Sociological Review, 27}, 799--811.
#' @examples
#' ratings <- rbind(c(8, 4, 2), c(2, 5, 3), c(1, 3, 7))
#' goodman_kruskal_gamma(ratings)
#' somers_d(ratings)
#' @export
goodman_kruskal_gamma <- function(counts, conf_level = 0.95) {
  .ordinal_association(counts, conf_level, "gamma")
}

#' @rdname goodman_kruskal_gamma
#' @export
somers_d <- function(counts, conf_level = 0.95) {
  .ordinal_association(counts, conf_level, "somers_d")
}

.ordinal_association <- function(counts, level, term) {
  .dmar_check_conf_level(level)
  x <- .contingency_counts(counts)
  n <- sum(x)
  p <- x/n
  pairs <- .ordinal_pairs(p)
  concordant <- pairs$concordant
  discordant <- pairs$discordant
  balance <- concordant - discordant
  untied <- if (term == "gamma") concordant + discordant else 1 - rowSums(p)
  den <- sum(p*untied)
  if (den <= 0) {
    .dmar_refuse("No untied pairs are available for this association.",
                 "argument_invalid", arg = "counts")
  }
  estimate <- max(-1, min(1, sum(p*balance)/den))
  influence <- 2*(balance - estimate*untied)/den
  se <- sqrt(sum(p*(influence - sum(p*influence))^2)/n)
  if (abs(estimate) < 1 - 8*.Machine$double.eps && se > 0) {
    z <- stats::qnorm((1 - level)/2, lower.tail = FALSE)
    bounds <- tanh(atanh(estimate) + c(-1, 1)*z*se/(1 - estimate^2))
    method <- "multinomial_delta"
  } else {
    bounds <- .ordinal_boundary(x, level, term)
    method <- "simultaneous_binomial"
  }
  out <- data.frame(term = c("ci_lower", term, "ci_upper", "se", "N"),
                    value = c(bounds[1L], estimate, bounds[2L], se, n))
  attr(out, "ci_method") <- method
  .as_dmar_tbl(out, conf_level = level)
}

.ordinal_pairs <- function(p) {
  nr <- nrow(p)
  nc <- ncol(p)
  # Prefix sums give the four strict quadrants in linear space and time.
  prefix <- matrix(0, nr + 1L, nc + 1L)
  for (i in seq_len(nr)) {
    prefix[i + 1L, -1L] <- prefix[i, -1L] + cumsum(p[i, ])
  }
  i <- seq_len(nr)
  j <- seq_len(nc)
  nw <- prefix[i, j, drop = FALSE]
  ne <- prefix[i, nc + 1L] - prefix[i, j + 1L, drop = FALSE]
  sw <- sweep(-prefix[i + 1L, j, drop = FALSE], 2L, prefix[nr + 1L, j], "+")
  se <- sweep(sum(p) - prefix[i + 1L, nc + 1L] +
                prefix[i + 1L, j + 1L, drop = FALSE],
              2L, prefix[nr + 1L, j + 1L], "-")
  list(concordant = pmax(nw + se, 0), discordant = pmax(ne + sw, 0))
}

.ordinal_boundary <- function(x, level, term) {
  cells <- .cell_bounds(x, sum(x), (1 - level)/(2*length(x)))
  pairs <- function(v) {
    p <- matrix(v, nrow(x), ncol(x))
    q <- .ordinal_pairs(p)
    # Ties on the column variable between distinct row categories.
    ties <- if (term == "gamma") {
      0
    } else {
      sum(p*pmax(sweep(-p, 2L, colSums(p), "+"), 0))
    }
    c(sum(p*q$concordant), sum(p*q$discordant), ties)
  }
  lo <- pairs(cells$lower)
  hi <- pairs(cells$upper)
  # (C-D)/(C+D+T) increases in C, decreases in D and moves towards
  # zero as T rises. Each bound uses the adverse endpoints separately.
  ratio <- function(c, d, t, fallback) {
    if (c + d + t == 0) fallback else (c - d)/(c + d + t)
  }
  c(ratio(lo[1L], hi[2L], if (lo[1L] < hi[2L]) lo[3L] else hi[3L], -1),
    ratio(hi[1L], lo[2L], if (hi[1L] > lo[2L]) lo[3L] else hi[3L], 1))
}
