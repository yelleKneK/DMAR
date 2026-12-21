#' Score Named Scales With Explicit Item Keys
#'
#' Form respondent-level scores from prespecified signed weights. A negative
#' weight reflects the item about its stated response bounds before weighting.
#' @param data A data frame of numeric item responses.
#' @param keys Named list, one numeric vector per scale. Name each nonzero
#'   signed weight with its item column. An item may belong to several scales.
#' @param bounds Optional two-column matrix of lower and upper response
#'   bounds, with item names as row names. Required for reversed items.
#' @param min_items Minimum observed items per scale. The default requires
#'   every item. Supply one integer for all scales or a named integer vector.
#' @param statistic Use \code{"mean"} for the weighted mean of observed
#'   items. Use \code{"sum"} for a complete weighted sum. The sum requires
#'   every item to preserve its scale.
#' @return A table with input row position, scale, observed and total item
#'   counts, and score. An insufficiently complete response has a missing
#'   score. Rows are retained in input order within each scale.
#' @examples
#' x <- data.frame(a = c(1, 3), b = c(5, 1))
#' score_scales(x, list(trust = c(a = 1, b = -1)),
#'   bounds = rbind(b = c(1, 5))
#' )
#' @export
score_scales <- function(data, keys, bounds = NULL, min_items = NULL,
                         statistic = c("mean", "sum")) {
  if (!missing(statistic)) .dmar_check_method(statistic, "statistic")
  statistic <- match.arg(statistic)
  named <- function(x) {
    !is.null(names(x)) && !anyNA(names(x)) && all(nzchar(names(x))) &&
      !anyDuplicated(names(x))
  }
  valid <- function(x) {
    is.numeric(x) && length(x) > 0L && is.null(dim(x)) && named(x) &&
      all(is.finite(x)) && all(x != 0)
  }
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data))) {
    .dmar_refuse_argument("Supply a data frame with cases and unique columns.",
      arg = "data"
    )
  }
  if (!is.list(keys) || !length(keys) || !named(keys) ||
        !all(vapply(keys, valid, logical(1)))) {
    .dmar_refuse_argument("Supply a named list of named, nonzero item weights.",
      arg = "keys"
    )
  }
  items <- unique(unlist(lapply(keys, names), use.names = FALSE))
  if (!all(items %in% names(data)) ||
    !all(vapply(data[items], function(z) {
      is.numeric(z) &&
        is.null(dim(z)) && !any(is.infinite(z))
    }, logical(1)))) {
    .dmar_refuse_argument(
      "The keys must select numeric items with finite or missing responses.",
      arg = c("data", "keys")
    )
  }
  reverse <- unique(unlist(lapply(keys, function(w) names(w)[w < 0]),
    use.names = FALSE
  ))
  if (!is.null(bounds)) {
    bounds <- as.matrix(bounds)
    if (!is.numeric(bounds) || ncol(bounds) != 2L || any(!is.finite(bounds)) ||
      is.null(rownames(bounds)) || anyDuplicated(rownames(bounds)) ||
      !all(rownames(bounds) %in% items) || any(bounds[, 1L] >= bounds[
      ,
      2L
    ])) {
      .dmar_refuse_argument("Supply named finite lower and upper item bounds.",
        arg = "bounds"
      )
    }
    for (item in rownames(bounds)) {
      z <- data[[item]]
      if (any(z < bounds[item, 1L] | z > bounds[item, 2L], na.rm = TRUE)) {
        .dmar_refuse_argument(
          paste(
            "A response is outside its bounds for",
            item
          ),
          arg = c("data", "bounds")
        )
      }
    }
  }
  if (!all(reverse %in% rownames(bounds))) {
    .dmar_refuse_argument("Reversed items need explicit response bounds.",
      arg = "bounds"
    )
  }
  counts <- lengths(keys)
  minimum <- min_items
  if (is.null(minimum)) minimum <- counts
  if (length(minimum) == 1L && is.null(names(minimum))) {
    minimum <- stats::setNames(rep(minimum, length(keys)), names(keys))
  }
  if (!is.numeric(minimum) || !named(minimum) ||
        !setequal(names(minimum), names(keys))) {
    .dmar_refuse_argument(
      "Give a minimum for each scale or one common minimum.",
      arg = "min_items"
    )
  }
  minimum <- minimum[names(keys)]
  if (any(!is.finite(minimum)) || any(minimum != floor(minimum)) ||
        any(minimum < 1 | minimum > counts) ||
        (statistic == "sum" && any(minimum != counts))) {
    .dmar_refuse_argument(
      "Minima must be attainable; sums require complete items.",
      arg = "min_items"
    )
  }
  tables <- lapply(names(keys), function(key) {
    w <- keys[[key]]
    z <- as.matrix(data[names(w)])
    for (item in names(w)[w < 0]) {
      z[, item] <- bounds[item, 1L] + (bounds[item, 2L] - z[, item])
    }
    known <- !is.na(z)
    z[!known] <- 0
    score <- drop(z %*% abs(w))
    observed <- rowSums(known)
    if (statistic == "mean") {
      denominator <- drop(known %*% abs(w))
      score <- score/ifelse(denominator > 0, denominator, NA_real_)
    }
    score[observed < minimum[key]] <- NA_real_
    data.frame(
      row = seq_len(nrow(data)), scale = key, n_items = length(w),
      n_observed = observed, score = score, row.names = NULL
    )
  })
  do.call(rbind, tables)
}
