#' Generalizability and Decision Studies for Persons, Items and Raters
#'
#' Estimate the components of a fully crossed random-effects design and
#' evaluate relative and absolute decisions for specified assessment lengths.
#' @param scores Numeric array with dimensions person, item and rater, in that
#'   order. Each cell contains one complete score. Both facets are random.
#' @param n_items,n_raters Positive integers for the decision study. Defaults
#'   use the corresponding observed facet sizes. Supply equal-length vectors
#'   to compare several proposed designs.
#' @param conf_level Simultaneous confidence level for the Gaussian model.
#' @details With one score per cell the three-way interaction and measurement
#'   error are inseparable. The seven balanced ANOVA mean squares give seven
#'   method-of-moments variance components. The point estimates retain their
#'   signs. A negative estimated component is reported and needs interpretation.
#'   Person-by-item, person-by-rater and residual error determine the relative
#'   coefficient. Absolute decisions also include item severity, rater severity
#'   and the item-by-rater interaction.
#'
#' Under independent Gaussian random effects, the orthogonal stratum mean
#' squares are independent scaled chi-squares. Simultaneous intervals for their
#' expectations use a Sidak adjustment over seven strata. Linear interval
#' arithmetic propagates these bounds through the expected mean squares.
#' Nonnegative component bounds then give conservative joint bounds for both
#' coefficients. This construction may give wide intervals when few raters or
#' items are observed. A signed moment estimate that gives a negative error
#' variance or a coefficient outside its parameter space yields an unavailable
#' coefficient.
#' @return A list with variance components and simultaneous bounds, the
#'   stratum mean squares and degrees of freedom, and a decision-study table.
#' @references Brennan, R. L. (2001). \emph{Generalizability theory}. Springer.
#'   \doi{10.1007/978-1-4757-3456-0}
#' @examples
#' set.seed(4)
#' x <- array(rnorm(40*6*3), c(40, 6, 3))
#' x <- sweep(x, 1, rnorm(40), "+")
#' generalizability_study(x, n_items = c(6, 12), n_raters = c(3, 3))
#' @export
generalizability_study <- function(scores, n_items = dim(scores)[2L],
                                   n_raters = dim(scores)[3L], conf_level =
                                     0.95) {
  .dmar_check_conf_level(conf_level)
  n <- dim(scores)
  if (!is.numeric(scores) || is.complex(scores) || length(n) != 3L ||
        any(n < 2L) || any(!is.finite(scores))) {
    .dmar_refuse_argument(
      base::c(
        "Supply a finite, balanced persons by items by raters array with ",
        "at least two levels per facet."
      ),
      arg = "scores"
    )
  }
  valid <- function(x) {
    is.numeric(x) && length(x) > 0 && all(is.finite(
      x
    ) & x >= 1 & x == floor(x))
  }
  if (!valid(n_items) || !valid(n_raters) || length(n_items) != length(
    n_raters
  )) {
    .dmar_refuse_argument(
      base::c(
        "Decision-study facet counts require positive integers and ",
        "matching lengths."
      ),
      arg = c("n_items", "n_raters")
    )
  }
  # For each subset of the three dimensions, subtract projections on its
  # proper subsets. This computes the orthogonal ANOVA without a design matrix.
  terms <- list(
    person = 1L, item = 2L, rater = 3L, person_item = 1:2,
    person_rater = c(1L, 3L), item_rater = 2:3, residual = 1:3
  )
  contains <- function(a, b) all(a %in% b)
  x <- scores - mean(scores)
  ss <- numeric(7L)
  df <- vapply(terms, function(s) prod(n[s] - 1), numeric(1))
  A <- matrix(0, 7L, 7L, dimnames = list(names(terms), names(terms)))
  for (i in seq_along(terms)) {
    s <- terms[[i]]
    total <- if (length(s) == 3L) sum(x^2) else prod(n[-s])*sum(apply(
      x, s,
      mean
    )^2)
    sub <- vapply(
      terms, function(t) length(t) < length(s) && contains(t, s),
      logical(1)
    )
    ss[i] <- max(0, total - sum(ss[sub]))
    for (j in seq_along(terms)) {
      t <- terms[[j]]
      if (contains(s, t)) A[i, j] <- prod(n[setdiff(1:3, t)])
    }
  }
  ms <- ss/df
  inv <- solve(A)
  components <- drop(inv %*% ms)
  tail <- -expm1(log(conf_level)/7)/2
  low <- df*ms/stats::qchisq(tail, df, lower.tail = FALSE)
  high <- df*ms/stats::qchisq(tail, df)
  pos <- pmax(inv, 0)
  neg <- pmin(inv, 0)
  lo <- pmax(0, drop(pos %*% low + neg %*% high))
  hi <- drop(pos %*% high + neg %*% low)
  empty <- any(hi < lo)
  if (empty) lo[] <- hi[] <- NA_real_
  if (any(components < 0) || empty) {
    .dmar_warn(
      base::c(
        "Inspect the signed variance components and simultaneous bounds ",
        "before interpreting this study."
      ),
      "result_qualified",
      negative = names(components)[components < 0], empty = empty
    )
  }
  ratio <- function(person, error) {
    if (is.finite(person + error) && person >= 0 &&
          error >= 0 && person + error > 0) {
      unname(person/(person + error))
    } else {
      NA_real_
    }
  }
  for_design <- function(i, r) {
    rel <- c(0, 0, 0, 1/i, 1/r, 0, 1/(i*r))
    abs <- rel + c(0, 1/i, 1/r, 0, 0, 1/(i*r), 0)
    weight <- function(w) {
      error <- sum(w*components)
      c(
        error = error, coefficient = ratio(components[1L], error),
        ci_lower = ratio(lo[1L], sum(w*hi)), ci_upper = ratio(
          hi[1L],
          sum(w*lo)
        )
      )
    }
    result <- as.data.frame(rbind(weight(rel), weight(abs)))
    data.frame(
      n_items = i, n_raters = r, decision = c("relative", "absolute"),
      result, row.names = NULL
    )
  }
  decisions <- do.call(rbind, Map(for_design, n_items, n_raters))
  list(
    components = data.frame(
      component = names(terms), estimate = unname(components),
      ci_lower = unname(lo), ci_upper = unname(hi)
    ), decisions = decisions,
    strata = data.frame(
      stratum = names(terms), df = unname(df), mean_square = unname(ms),
      expected_ms_lower = unname(low), expected_ms_upper = unname(high)
    ),
    sample_sizes = stats::setNames(n, c("persons", "items", "raters")),
    conf_level = conf_level
  )
}
