#' Substantive Validity From Judges' Item Assignments
#'
#' Summarize how often judges assign each item to its intended construct
#' and how far this proportion exceeds that of its strongest competitor.
#' @param assignments Character matrix or data frame. Rows are items,
#'   columns are judges. Each nonmissing entry is a construct label.
#' @param target Character vector of intended constructs in item order.
#'   If named, its names must match the item identifiers and determine order.
#' @param constructs Character vector of all available construct labels,
#'   including categories with zero observed assignments.
#' @param conf_level Nominal confidence level for each item's intervals.
#' @details The proportion of substantive agreement is the target count
#'   divided by the number of judges responding to the item. The coefficient
#'   of substantive validity subtracts the largest competing count from the
#'   target count before dividing. Missing assignments are omitted per item.
#'
#'   Under independent judges with common category probabilities, the
#'   agreement interval is the exact binomial interval. For the coefficient,
#'   simultaneous Bonferroni binomial limits on the category probabilities
#'   bound the difference between the target and the largest competitor.
#'   This conservative construction accounts for the data-dependent choice
#'   of competitor and for ties. Intervals are per item.
#' @return One row per item with judge counts, both indices and their limits.
#'   An item with no responding judges has missing estimates and limits.
#' @references Anderson, J. C., & Gerbing, D. W. (1991). Predicting the
#'   performance of measures in a confirmatory factor analysis with a pretest
#'   assessment of their substantive validities. \emph{Journal of Applied
#'   Psychology, 76}, 732--740. \doi{10.1037/0021-9010.76.5.732}
#' @seealso \code{\link{content_validity_index}}
#' @examples
#' votes <- rbind(item1 = c("A", "B", "A"), item2 = c("B", "B", NA))
#' substantive_validity(votes, c("A", "B"), c("A", "B"))
#' @export
substantive_validity <- function(assignments, target, constructs,
                                 conf_level = 0.95) {
  .dmar_check_conf_level(conf_level)
  if (is.data.frame(assignments)) assignments <- as.matrix(assignments)
  if (!is.matrix(assignments) || !is.character(assignments) ||
        any(dim(assignments) == 0L)) {
    .dmar_refuse_argument("Supply an items-by-judges matrix of labels.",
      arg = "assignments"
    )
  }
  if (!is.character(constructs) || length(constructs) < 2L ||
    anyNA(constructs) || any(!nzchar(constructs)) || anyDuplicated(
    constructs
  )) {
    .dmar_refuse_argument("Supply at least two distinct construct labels.",
      arg = "constructs"
    )
  }
  item <- rownames(assignments)
  if (is.null(item)) item <- paste0("item_", seq_len(nrow(assignments)))
  if (anyNA(item) || any(!nzchar(item)) || anyDuplicated(item)) {
    .dmar_refuse_argument("Supply distinct item identifiers.",
      arg = "assignments"
    )
  }
  if (!is.character(target) || length(target) != length(item) ||
        !all(target %in% constructs) ||
        (!is.null(names(target)) && !setequal(names(target), item))) {
    .dmar_refuse_argument("Specify one intended construct for each item.",
      arg = "target"
    )
  }
  if (!is.null(names(target))) target <- unname(target[item])
  if (!all(assignments[!is.na(assignments)] %in% constructs)) {
    .dmar_refuse_argument("An assignment uses an unknown construct label.",
      arg = c("assignments", "constructs")
    )
  }
  K <- length(constructs)
  binomial <- function(x, n, tail) {
    # Separate tails retain accuracy at confidence levels close to one.
    lower <- if (x == 0L) 0 else stats::qbeta(tail, x, n - x + 1)
    upper <- if (x == n) 1 else stats::qbeta(tail, x + 1, n - x,
      lower.tail = FALSE
    )
    c(lower, upper)
  }
  tail <- (1 - conf_level)/2
  out <- data.frame(
    item = item, target = target, N = 0L, n_missing = 0L,
    n_target = 0L, n_competitor = 0L, psa = NA_real_, psa_ci_lower = NA_real_,
    psa_ci_upper = NA_real_, csv = NA_real_, csv_ci_lower = NA_real_,
    csv_ci_upper = NA_real_
  )
  for (i in seq_along(item)) {
    counts <- tabulate(match(assignments[i, ], constructs), nbins = K)
    n <- sum(counts)
    idx <- match(target[i], constructs)
    out$N[i] <- n
    out$n_missing[i] <- ncol(assignments) - n
    if (n == 0L) next
    hits <- counts[idx]
    other <- max(counts[-idx])
    limits <- vapply(counts, binomial, numeric(2L), n = n, tail = tail/K)
    out[i, c(
      "n_target", "n_competitor", "psa", "psa_ci_lower",
      "psa_ci_upper", "csv", "csv_ci_lower", "csv_ci_upper"
    )] <- as.list(c(
      hits, other, hits/n, binomial(hits, n, tail), (hits - other)/n,
      limits[1L, idx] - max(limits[2L, -idx]),
      limits[2L, idx] - max(limits[1L, -idx])
    ))
  }
  .as_dmar_tbl(out, conf_level = conf_level)
}
