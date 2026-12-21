#' Signed Phi and Cramer's V for Contingency Tables
#'
#' @description Estimate the signed association between two binary
#'   variables, or the strength of nominal association in a rectangular
#'   table. Both variables have random margins under multinomial sampling.
#' @param counts A two-by-two count table for phi, or any count table
#'   with at least two rows and columns for Cramer's V. Margins must be
#'   positive. For phi the positive diagonal joins the first row to the
#'   first column and the second row to the second column. For Cramer's
#'   V, a Pearson independence test from \code{stats::chisq.test()} is
#'   also accepted. The statistic is recomputed from its observed counts
#'   without continuity correction. Numeric data frames supplied as
#'   \code{counts} are count tables.
#' @param conf_level Nominal confidence level.
#' @param ci_method Interval for Cramer's V. The default
#'   \code{"noncentral_chisq"} transforms each noncentrality limit
#'   directly. \code{"smithson"} adds the degrees of freedom before the
#'   transformation, following Smithson (2003) and
#'   \code{confintr::ci_cramersv()}. \code{"percentile"} requests a paired
#'   bootstrap interval. See Details for their coverage.
#' @param alpha_lower,alpha_upper Error probabilities for the lower and upper
#'   limits of V. Supply both for unequal tails. A zero lower allocation fixes
#'   the lower bound at zero; a zero upper allocation fixes the upper at one.
#'   Without these arguments the total error is split equally.
#' @param B Number of attempted bootstrap samples for a bootstrap interval.
#' @param seed Optional integer seed. A supplied seed preserves the caller's
#'   random-number state.
#' @param data A two-column data frame of paired categorical observations
#'   for Cramer's V. Supply either \code{counts} or \code{data}. Rows
#'   missing either variable and unobserved categories are omitted.
#' @details Phi is the Pearson correlation of the two binary indicators.
#'   Its interval is the smallest interval containing two others. The first
#'   uses the multinomial delta-method variance of the correlation at the
#'   estimate, transformed by Fisher's hyperbolic arctangent. At a perfect
#'   sample correlation, the delta standard error is zero, and a
#'   conservative interval is obtained instead by simultaneously bounding
#'   the two marginal probabilities and their intersection using three
#'   Bonferroni-adjusted exact binomial intervals. The second contains each
#'   value \eqn{\phi_0} for which the squared difference between the
#'   estimate and \eqn{\phi_0} is at most the one-degree-of-freedom
#'   chi-square critical value times the delta-method variance evaluated
#'   at the cell probabilities with the observed margins and correlation
#'   \eqn{\phi_0}. At \eqn{\phi_0 = 0} that statistic is Pearson's
#'   chi-square, so the interval contains zero whenever Pearson's test
#'   retains independence at the interval's level. The observed margins
#'   limit the correlations they allow, and a limit of the second interval
#'   can stop at that edge.
#'
#'   The first interval alone is too short when one category of each
#'   variable is rare, so that the smallest expected count (N times the
#'   product of a row and a column proportion) is small: its variance,
#'   estimated at the observed proportions, is then often too small near
#'   zero. With row proportions .9 and .1 and column proportions .8 and .2
#'   at N = 60, where the smallest expected count is 1.2, nominal 95\%
#'   delta-method intervals contained phi in .698 of samples at
#'   independence and .831 at phi = .1. The second interval alone can stop
#'   short at the margin edge away from zero. Over every possible table in
#'   34 designs (balanced margins, .7 and .3 by .6 and .4, and .9 and .1 by
#'   .8 and .2; N = 60 and 300; phi from -.3 to .9), the nominal 95\%
#'   interval reported here contained phi in .945 to .992 of samples. Its
#'   expected width was within 6\% of the delta-method width except with
#'   the most unequal margins, where it was up to 59\% wider. The
#'   \code{chisq} and \code{df} rows give Pearson's test of independence.
#'
#'   Cramer's V is the square root of the uncorrected Pearson chi-square
#'   statistic divided by \eqn{N m}, where \eqn{m=\min(r-1,c-1)}.
#'   The two analytical methods invert the requested tails of the noncentral
#'   chi-square distribution using \code{\link{ci_nc_chisq}}. The default
#'   direct method maps each noncentrality limit \eqn{\lambda} to
#'   \eqn{\sqrt{\lambda/(N m)}}, bounded by one. Its lower limit is zero
#'   exactly when Pearson's test retains independence at
#'   \code{alpha_lower}. When the statistic is at or below the central
#'   chi-square quantile for \code{alpha_upper}, no nonnegative
#'   noncentrality reaches the upper tail, and simultaneous exact binomial
#'   bounds on cell and marginal probabilities give a conservative upper V
#'   limit. The \code{"smithson"} method maps each limit to
#'   \eqn{\sqrt{(\lambda+df)/(N m)}}, as in Smithson (2003) and
#'   \code{confintr::ci_cramersv()}. A zero lower noncentrality gives a
#'   lower V limit of zero, limits are bounded by one, and if no upper
#'   noncentrality exists, the upper V limit is one. DMAR searches the full
#'   nonnegative range for each root. At low confidence levels this can
#'   give a positive lower limit when the narrower numerical search in
#'   \code{confintr::ci_cramersv()} returns zero. For large
#'   noncentralities the tails are evaluated as Poisson mixtures of
#'   central chi-square distributions. Small expected counts can impair
#'   the chi-square approximation.
#'
#'   The direct method is the default because Smithson's mapping cannot
#'   give a lower limit strictly between zero and \eqn{\sqrt{df/(N m)}}:
#'   a zero lower noncentrality gives zero, and any positive one gives at
#'   least that value. For a two-by-three table this gap is .183 at
#'   N = 60 and .045 at N = 1,000, so at any sample size the Smithson
#'   interval contains a V near the gap less often than nominal. Thirteen
#'   two-by-three designs were evaluated, with balanced margins or with
#'   row proportions .8 and .2 and column proportions .6, .3 and .1, and
#'   V from 0 to .5. Over every possible table at N = 60, nominal 95\%
#'   Smithson intervals contained V in .849 to .983 of samples and direct
#'   intervals in .949 to .991. In 20,000 simulated samples per design at
#'   N = 150, 300 and 1,000, the rates were .869 to .992 for Smithson
#'   intervals and .944 to .993 for direct intervals. Mean direct widths
#'   ranged from 19\% narrower to 10\% wider than Smithson widths. Over
#'   every possible two-by-two table with balanced margins, V from 0 to .7,
#'   and N = 60 or 300, direct intervals contained V in .954 to .994 of
#'   samples and Smithson intervals in .915 to .995. Use
#'   \code{"smithson"} to reproduce Smithson (2003) or
#'   \code{confintr::ci_cramersv()}.
#'
#'   Both analytical intervals rely on the noncentral chi-square
#'   distribution of the Pearson statistic, an approximation for
#'   associations near independence. Away from independence with unequal
#'   margins the statistic varies more than that distribution allows. For
#'   a two-by-two table with row proportions .9 and .1 and column
#'   proportions .8 and .2, both intervals contained V in .884 to .903 of
#'   samples at V = .3 and N = 60 and 300, and the direct interval in .927
#'   at V = .1 and N = 300. For a two-by-two table, \code{phi()} estimates
#'   the same strength with its sign and contained phi in .945 to .974 of
#'   samples in those designs.
#'
#'   The bootstrap resamples whole categorical pairs from the empirical
#'   multinomial distribution, recomputing both margins and the Pearson
#'   statistic. Each percentile limit is mapped to noncentrality by subtracting
#'   its degrees of freedom and truncating at zero, then transformed as for
#'   Smithson's interval. A positive lower V limit also requires rejection
#'   of independence by the Pearson test at \code{alpha_lower}. This
#'   guards the lower limit at independence, where an ordinary percentile
#'   of the nonnegative V estimates can exclude zero. These are approximate
#'   intervals for fixed table dimensions. Sparse tables and associations
#'   close to a boundary can give poor coverage. A resample with any empty
#'   margin is unavailable. Remaining quantiles are conditional on positive
#'   margins; the returned counts record all attempts. Constant resampled
#'   statistics cannot establish an informative bootstrap limit. In balanced
#'   binary tables with population V = 0.5, nominal 95\% percentile intervals
#'   covered in 920 of 1,000 samples of size 60 and 950 of 1,000 samples of
#'   size 300. At independence, the corresponding rates were .998 and .993.
#'   See \code{\link{dmar_bootstrap}}.
#' @return A fitted table with the interval, coefficient, sample size,
#'   and uncorrected Pearson statistic and degrees of freedom. Its
#'   \code{ci_method} attribute identifies the interval construction.
#' @references Agresti, A. (2013). \emph{Categorical data analysis}
#'   (3rd ed.), Section 16.1.5. Wiley.
#'
#'   Smithson, M. (2003). \emph{Confidence intervals}, pp. 40--41. Sage.
#' @examples
#' groups <- rbind(c(10, 14), c(18, 8))
#' phi(groups)
#' cramers_V(groups)
#' cramers_V(groups, ci_method = "smithson")
#' cramers_V(data = mtcars[c("am", "vs")])
#' cramers_V(groups, alpha_lower = 0, alpha_upper = 0.05)
#' cramers_V(groups, ci_method = "percentile", B = 500, seed = 1989)
#' @export
phi <- function(counts, conf_level = 0.95) {
  .dmar_check_conf_level(conf_level)
  counts <- .contingency_counts(counts, binary = FALSE)
  if (any(dim(counts) != 2L)) {
    .dmar_refuse_argument("Phi requires two rows and two columns.",
                          arg = "counts")
  }
  n <- sum(counts)
  p <- counts/n
  a <- sum(p[1L, ])
  b <- sum(p[, 1L])
  u <- (c(1, 0) - a)/sqrt(a*(1 - a))
  v <- (c(1, 0) - b)/sqrt(b*(1 - b))
  rho <- max(-1, min(1, sum(p*outer(u, v))))
  influence <- outer(u, v) - rho*outer(u^2, v^2, "+")/2
  se <- sqrt(sum(p*influence^2)/n)
  if (abs(rho) >= 1 - 8*.Machine$double.eps || se == 0) {
    bounds <- .phi_boundary(counts, conf_level)
    method <- "simultaneous_binomial_null_variance"
  } else {
    z <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)
    bounds <- tanh(atanh(rho) + c(-1, 1)*z*se/(1 - rho^2))
    method <- "multinomial_delta_null_variance"
  }
  null_bounds <- .phi_null_variance(rho, a, b, n, conf_level)
  bounds <- c(min(bounds[1L], null_bounds[1L]),
              max(bounds[2L], null_bounds[2L]))
  .association_table("phi", rho, bounds, n, n*rho^2, 1, conf_level, method)
}

#' @rdname phi
#' @export
cramers_V <- function(counts = NULL, conf_level = 0.95,
                      ci_method = "noncentral_chisq", data = NULL,
                      alpha_lower = NULL, alpha_upper = NULL,
                      B = 2000L, seed = NULL) {
  tails <- .ci_resolve_tails(conf_level, alpha_lower, alpha_upper,
                             level_missing = missing(conf_level))
  conf_level <- tails$conf_level
  alpha_lower <- tails$alpha_lower
  alpha_upper <- tails$alpha_upper
  .dmar_check_seed(seed)
  .dmar_check_method(ci_method, "ci_method")
  if (!ci_method %in% c("noncentral_chisq", "smithson", "percentile")) {
    .dmar_refuse_argument(
      "Choose 'noncentral_chisq', 'smithson' or 'percentile'.",
      arg = "ci_method"
    )
  }
  if (!missing(B)) .dmar_check_B_method(ci_method, "percentile")
  if (!is.null(data)) {
    if (!is.null(counts) || !is.data.frame(data) || ncol(data) != 2L ||
          !all(vapply(data, is.atomic, logical(1L))) ||
          any(vapply(data, function(x) !is.null(dim(x)), logical(1L)))) {
      .dmar_refuse_argument(
        "Supply a count table or two columns of paired observations.",
        arg = c("counts", "data")
      )
    }
    paired <- stats::complete.cases(data)
    counts <- table(factor(data[[1L]][paired]), factor(data[[2L]][paired]))
  } else if (inherits(counts, "htest")) {
    if (!identical(names(counts$statistic), "X-squared") ||
          !is.matrix(counts$observed)) {
      .dmar_refuse_argument("Supply a Pearson test of a two-way count table.",
                            arg = "counts")
    }
    counts <- counts$observed
  }
  counts <- .contingency_counts(counts)
  n <- sum(counts)
  cells <- outer(rowSums(counts)/n, colSums(counts))
  chisq <- sum((counts - cells)^2/cells)
  df <- prod(as.double(dim(counts) - 1L))
  k <- min(dim(counts)) - 1
  v <- min(1, sqrt(chisq/(n*k)))
  central <- stats::pchisq(chisq, df)
  method <- ci_method
  verdict <- NULL
  if (ci_method == "percentile") {
    boot <- .cramer_bootstrap(counts, chisq, df, k, tails, B, seed)
    bounds <- boot$limits
    verdict <- boot$verdict
  } else if (ci_method == "noncentral_chisq" && alpha_upper > 0 &&
               central <= alpha_upper) {
    error <- if (alpha_lower == alpha_upper) 1 - conf_level else alpha_upper
    bounds <- c(0, .cramer_upper(counts, error))
    method <- "simultaneous_binomial"
  } else if (central < alpha_upper && chisq != stats::qchisq(alpha_upper, df)) {
    .dmar_warn(c("The upper noncentrality limit is unavailable. ",
                 "The upper limit for Cramer's V is set to one."),
               "result_qualified", extra_class = "dmar_nc_upper_unavailable")
    bounds <- c(0, 1)
  } else {
    nc <- withCallingHandlers(
      ci_nc_chisq(chisq, df = df, conf_level = NULL,
                  alpha_lower = alpha_lower, alpha_upper = alpha_upper,
                  verbose = FALSE),
      dmar_nc_lower_boundary = function(w) {
        # A zero lower V limit is the ordinary result when Pearson's test
        # retains independence at alpha_lower.
        invokeRestart("muffleWarning")
      }
    )
    limits <- nc$value[match(c("ci_lower", "ci_upper"), nc$term)]
    adjustment <- if (ci_method == "smithson") df else 0
    bounds <- pmin(1, sqrt((limits + adjustment)/(n*k)))
    if (limits[1L] == 0) bounds[1L] <- 0
  }
  out <- .association_table("cramers_V", v, bounds, n, chisq, df,
                            conf_level, method,
                            tail_areas = .tail_areas(alpha_lower, alpha_upper))
  if (!is.null(verdict)) out <- .dmar_boot_attrs(out, verdict)
  out
}

.association_table <- function(term, estimate, bounds, n, chisq, df, level,
                               method, tail_areas = NULL) {
  out <- data.frame(term = c("ci_lower", term, "ci_upper", "N", "chisq", "df"),
                    value = c(bounds[1L], estimate, bounds[2L], n, chisq, df))
  attr(out, "ci_method") <- method
  .as_dmar_tbl(out, conf_level = level, tail_areas = tail_areas)
}

# Exact marginal binomial bounds with a per-tail Bonferroni allocation.
.cell_bounds <- function(x, n, tail) {
  lower <- upper <- as.double(x)
  pos <- x > 0
  lower[pos] <- stats::qbeta(tail, x[pos], n - x[pos] + 1)
  upper[] <- 1
  pos <- x < n
  upper[pos] <- stats::qbeta(tail, x[pos] + 1, n - x[pos], lower.tail = FALSE)
  list(lower = lower, upper = upper)
}

.phi_null_variance <- function(rho, a, b, n, level) {
  # Limits of the phi0 values with (rho - phi0)^2 at most the chi-square
  # critical value times the delta-method variance of rho evaluated at the
  # cell probabilities that have the observed margins a and b and
  # correlation phi0. At phi0 = 0 the statistic is Pearson's chi-square.
  # Those margins confine phi0 to a range; a limit can stop at its edge.
  critical <- stats::qchisq(level, 1)
  scale <- sqrt(a*(1 - a)*b*(1 - b))
  u <- (c(1, 0) - a)/sqrt(a*(1 - a))
  v <- (c(1, 0) - b)/sqrt(b*(1 - b))
  independent <- outer(c(a, 1 - a), c(b, 1 - b))
  direction <- matrix(c(1, -1, -1, 1), 2L)
  statistic <- function(phi0) {
    if (phi0 == rho) return(0)
    cells <- independent + phi0*scale*direction
    influence <- outer(u, v) - phi0*outer(u^2, v^2, "+")/2
    variance <- sum(cells*influence^2)/n
    if (variance <= 1e-14) return(Inf)
    (rho - phi0)^2/variance
  }
  edge <- c(-min(sqrt(a*b/((1 - a)*(1 - b))),
                 sqrt((1 - a)*(1 - b)/(a*b))),
            min(sqrt(a*(1 - b)/((1 - a)*b)), sqrt((1 - a)*b/(a*(1 - b)))))
  edge <- c(min(edge[1L], rho), max(edge[2L], rho))
  vapply(edge, function(end) {
    if (statistic(end) <= critical) return(end)
    inside <- rho
    outside <- end
    for (i in seq_len(80L)) {
      middle <- (inside + outside)/2
      if (statistic(middle) <= critical) inside <- middle else outside <- middle
    }
    (inside + outside)/2
  }, numeric(1L))
}

.phi_boundary <- function(counts, level) {
  n <- sum(counts)
  ci <- .cell_bounds(c(sum(counts[1L, ]), sum(counts[, 1L]), counts[1L, 1L]),
                     n, (1 - level)/6)
  a <- ci$lower
  b <- ci$upper
  covariance <- c(a[3L] - b[1L]*b[2L], b[3L] - a[1L]*a[2L])
  a <- a[1:2]
  b <- b[1:2]
  low <- sqrt(prod(pmin(a*(1 - a), b*(1 - b))))
  midpoint <- pmax(a, pmin(0.5, b))
  high <- sqrt(prod(midpoint*(1 - midpoint)))
  if (low == 0) return(c(-1, 1))
  c(max(-1, covariance[1L]/if (covariance[1L] < 0) low else high),
    min(1, covariance[2L]/if (covariance[2L] > 0) low else high))
}

.cramer_upper <- function(counts, error) {
  n <- sum(counts)
  tail <- error/(2*(length(counts) + sum(dim(counts))))
  rows <- .cell_bounds(rowSums(counts), n, tail)
  columns <- .cell_bounds(colSums(counts), n, tail)
  cells <- .cell_bounds(counts, n, tail)
  lo <- outer(rows$lower, columns$lower)
  hi <- outer(rows$upper, columns$upper)
  difference <- pmax(abs(cells$lower - hi), abs(cells$upper - lo))
  min(1, sqrt(sum(difference^2/lo)/(min(dim(counts)) - 1)))
}
