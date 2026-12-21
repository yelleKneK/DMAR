#' Correlations Among Continuous and Ordered Items
#'
#' Continuous pairs use Pearson correlations, ordered pairs use
#' polychoric correlations (tetrachoric for two binary items), and mixed
#' pairs use polyserial correlations. Ordered categories represent
#' intervals of an underlying normal response. The joint distribution of
#' each latent-response pair is assumed bivariate normal. Estimates use
#' \code{\link[lavaan]{lavCor}} and its two-step thresholds.
#'
#' @param data A named data frame or matrix of item responses.
#' @param items Names of items to analyze. The default uses all columns.
#' @param ordered Names of ordered items, or \code{TRUE} for all items.
#'   Ordered factors are recognized automatically. Numeric category codes
#'   are ranked by their numeric values.
#' @param missing Use \code{"listwise"} for one complete-case sample or
#'   \code{"pairwise"} for available pairs and univariate thresholds.
#' @return A \code{\link{dmar_tbl}} with one row per unique pair, its
#'   correlation, method and joint observation count. The
#'   \code{correlation} attribute holds the named matrix. The
#'   \code{thresholds} table records each standardized threshold, the
#'   categories on either side and the number of observed responses.
#'   \code{sample_basis} records the missing-data method, input and used
#'   row counts, ordered items and positive-definiteness. A pairwise matrix
#'   can be indefinite. The estimates are returned without smoothing.
#' @examples
#' data <- data.frame(score = 1:10, response = ordered(rep(1:2, 5)))
#' item_correlations(data)
#' @export
item_correlations <- function(data, items = NULL, ordered = NULL,
                              missing = c("listwise", "pairwise")) {
  missing <- match.arg(missing)
  data <- .item_frame(data, items, 2L)
  if (identical(ordered, TRUE)) ordered <- names(data)
  if (identical(ordered, FALSE)) ordered <- NULL
  if (length(ordered) && (!is.character(ordered) || anyNA(ordered) ||
                            anyDuplicated(ordered) ||
                            !all(ordered %in% names(data)))) {
    .dmar_refuse_argument("'ordered' must identify analyzed items.",
      arg = "ordered"
    )
  }
  ordered <- union(ordered, names(data)[vapply(data, is.ordered, logical(1))])
  n_input <- nrow(data)
  observed <- !is.na(as.matrix(data))
  keep <- if (missing == "listwise") stats::complete.cases(data) else
    rowSums(observed) > 0L
  data <- data[keep, , drop = FALSE]
  for (name in names(data)) {
    x <- data[[name]]
    if (name %in% ordered) {
      if ((!is.numeric(x) && !is.ordered(x)) ||
            (is.numeric(x) && any(is.infinite(x))) ||
            length(unique(x[!is.na(x)])) < 2L ||
            (is.ordered(x) && any(table(x) == 0L))) {
        .dmar_refuse_argument(sprintf(
          "Ordered item '%s' needs observed, ordered categories.", name
        ), arg = "data")
      }
      data[[name]] <- as.ordered(x)
    } else if (!is.numeric(x) || any(is.infinite(x)) ||
                 length(unique(x[!is.na(x)])) < 2L) {
      .dmar_refuse_argument(sprintf(
        "Item '%s' needs varying numeric responses or an ordered scale.", name
      ), arg = "data")
    }
  }
  counts <- crossprod(!is.na(as.matrix(data)))
  if (any(counts < 3L)) {
    .dmar_refuse_argument(
      "At least three jointly observed rows are required for each pair.",
      arg = "data"
    )
  }
  thresholds <- data.frame(
    item = character(), lower_category = character(),
    upper_category = character(), threshold = numeric(),
    n = integer()
  )
  if (length(ordered)) {
    .fa_require_lavaan()
    # Use safe internal names so punctuation in user labels cannot be
    # parsed as model syntax. The returned rows use the original names.
    engine_data <- data
    engine_names <- paste0("v", seq_along(data))
    names(engine_data) <- engine_names
    ord <- match(ordered, names(data))
    fit <- lavaan::lavCor(engine_data,
      ordered = engine_names[ord],
      missing = missing, output = "fit"
    )
    stats <- lavaan::lavInspect(fit, "sampstat")
    R <- stats::cov2cor(as.matrix(stats[["cov"]]))
    dimnames(R) <- list(names(data), names(data))
    thresholds <- do.call(rbind, lapply(ord, function(j) {
      name <- names(data)[j]
      labels <- levels(data[[j]])
      k <- seq_len(length(labels) - 1L)
      terms <- paste0(engine_names[j], "|t", k)
      data.frame(
        item = name, lower_category = labels[k],
        upper_category = labels[k + 1L],
        threshold = unname(stats[["th"]][terms]), n = counts[j, j]
      )
    }))
  } else {
    R <- stats::cor(data, use = "pairwise.complete.obs")
  }
  pair <- which(upper.tri(R), arr.ind = TRUE)
  a <- rownames(R)[pair[, 1L]]
  b <- colnames(R)[pair[, 2L]]
  binary <- names(data)[vapply(data, nlevels, integer(1)) == 2L]
  method <- ifelse(a %in% ordered & b %in% ordered, "polychoric",
    ifelse(a %in% ordered | b %in% ordered, "polyserial",
      "pearson"
    )
  )
  method[a %in% binary & b %in% binary] <- "tetrachoric"
  out <- data.frame(
    item_1 = a, item_2 = b, correlation = as.numeric(R[pair]),
    method = method, n = as.integer(counts[pair])
  )
  attr(out, "correlation") <- R
  attr(out, "thresholds") <- thresholds
  attr(out, "sample_basis") <- list(
    missing = missing, n_input = n_input,
    n_used = sum(keep), ordered = ordered,
    positive_definite = all(is.finite(R)) &&
      min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) > 0
  )
  .as_dmar_tbl(out)
}

.item_frame <- function(data, items, minimum) {
  if (!is.data.frame(data) && !is.matrix(data)) {
    .dmar_refuse_argument("'data' must be a named data frame or matrix.",
      arg = "data"
    )
  }
  available <- colnames(data)
  if (is.null(items)) items <- available
  if (is.null(available) || anyNA(available) || any(!nzchar(available)) ||
        anyDuplicated(available) || !is.character(items) || anyNA(items) ||
        anyDuplicated(items) || length(items) < minimum ||
        !all(items %in% available)) {
    .dmar_refuse_argument(sprintf(
      "'items' must identify at least %d distinct named columns.", minimum
    ), arg = "items")
  }
  as.data.frame(data[, items, drop = FALSE], optional = TRUE)
}
