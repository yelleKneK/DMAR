#' Descriptive Statistics Within Observed Groups
#'
#' Apply \code{\link{descriptives}} independently in each observed group.
#' @param x A data frame of grouping and measurement columns.
#' @param by Names of one or more grouping columns. Missing grouping values
#'   form observed groups of their own. Unused factor levels are omitted.
#' @param correlations,listwise Passed to \code{\link{descriptives}} within
#'   each group after the grouping columns are removed.
#' @return A list with a \code{groups} table of group keys, row counts, and
#'   complete case counts. The \code{descriptives} table identifies the
#'   group for each variable summary. \code{correlations} contains the
#'   corresponding matrices in group order when requested.
#' @examples
#' descriptives_grouped(iris, "Species")$groups
#' @export
descriptives_grouped <- function(x, by, correlations = FALSE,
                                 listwise = FALSE) {
  if (!is.data.frame(x) || anyDuplicated(names(x)) || !nrow(x)) {
    .dmar_refuse_argument("Supply a nonempty data frame with unique names.",
      arg = "x"
    )
  }
  if (!is.character(by) || !length(by) || anyNA(by) || anyDuplicated(by) ||
        !all(by %in% names(x)) || length(by) == ncol(x)) {
    .dmar_refuse_argument(
      "Name grouping columns and leave variables to summarize.",
      arg = "by"
    )
  }
  if (any(by %in% c("group_id", "N", "N_complete")) ||
    any(!vapply(
      x[by], function(z) is.atomic(z) && is.null(dim(z)),
      logical(1)
    ))) {
    .dmar_refuse_argument(
      "Grouping columns must be atomic and use distinct result names.",
      arg = "by"
    )
  }
  .dmar_check_flag(correlations, "correlations")
  .dmar_check_flag(listwise, "listwise")
  group_codes <- lapply(x[by], function(z) match(z, unique(z)))
  group <- do.call(interaction, c(unname(group_codes), drop = TRUE))
  ids <- match(group, unique(group))
  rows <- split(seq_len(nrow(x)), factor(ids, levels = seq_len(max(ids))))
  groups <- x[!duplicated(ids), by, drop = FALSE]
  rownames(groups) <- NULL
  groups$group_id <- seq_along(rows)
  vars <- x[setdiff(names(x), by)]
  groups$N <- lengths(rows, use.names = FALSE)
  groups$N_complete <- vapply(rows, function(i) {
    sum(stats::complete.cases(
      vars[i, , drop = FALSE]
    ))
  }, integer(1), USE.NAMES = FALSE)
  summaries <- lapply(rows, function(i) {
    descriptives(vars[i, , drop = FALSE],
      correlations = correlations, listwise = listwise
    )
  })
  tables <- lapply(seq_along(rows), function(i) {
    cbind(group_id = i, summaries[[i]]$descriptives)
  })
  stats <- do.call(rbind, tables)
  rownames(stats) <- NULL
  list(
    groups = groups, descriptives = stats,
    correlations = if (correlations) unname(lapply(
      summaries, "[[",
      "correlations"
    )) else NULL
  )
}
