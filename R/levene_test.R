#' Levene and Brown--Forsythe Tests of Homogeneity of Spread
#'
#' Compare the mean absolute deviations about a group-specific median
#' (Brown--Forsythe) or mean (Levene) across independent groups.
#' @param x Numeric observations or a two-sided formula with a single group,
#'   such as \code{response ~ group}.
#' @param group Group membership for vector input, one value per observation.
#' @param data Data frame used to evaluate a formula.
#' @param center Group center. The default is \code{"median"}.
#' @param na_action Missing-data action applied jointly to response and group.
#'   The default omits incomplete pairs. Use \code{stats::na.fail} to refuse
#'   them.
#' @details The statistic is the between-group mean square divided by the
#'   within-group mean square of the absolute deviations. Its approximate
#'   F reference uses the number of groups minus one and the total number of
#'   observations minus the number of groups as degrees of freedom.
#'   Under a common distributional shape, differences in the mean absolute
#'   deviations reflect differences in scale. When shapes differ, equal
#'   variances alone need not imply equal mean absolute deviations.
#'   A group needs at least two observations. If all deviations are constant
#'   within groups, the F statistic is infinite when their group means
#'   differ and undefined when the group means agree.
#' @return A one-row fitted table with the F statistic, degrees of freedom,
#'   approximate p-value, number of groups, number of observations and center.
#' @references Brown, M. B., & Forsythe, A. B. (1974). Robust tests for the
#'   equality of variances. \emph{Journal of the American Statistical
#'   Association, 69}, 364--367. \doi{10.1080/01621459.1974.10482955}
#' @seealso \code{\link{obrien_test}}
#' @examples
#' levene_test(weight ~ group, data = PlantGrowth)
#' levene_test(PlantGrowth$weight, PlantGrowth$group, center = "mean")
#' @export
levene_test <- function(x, group = NULL, data = NULL,
                        center = c("median", "mean"),
                        na_action = stats::na.omit) {
  if (!missing(center)) .dmar_check_method(center, "center")
  center <- match.arg(center)
  frame <- .variance_group_data(x, group, data, na_action)
  y <- frame$response
  grp <- frame$group
  sizes <- tabulate(grp)
  if (any(sizes < 2L)) {
    .dmar_refuse_argument("Each group needs at least two observations.",
      arg = "group"
    )
  }

  # A common power-of-two scale leaves the F ratio unchanged and keeps
  # squared deviations representable for small or large response units.
  size <- max(abs(y))
  if (size > 0) y <- y/2^min(1023, floor(log2(size)))
  center_fn <- if (center == "median") stats::median else mean
  deviations <- abs(y - stats::ave(y, grp, FUN = center_fn))
  means <- as.numeric(tapply(deviations, grp, mean))
  df_1 <- length(sizes) - 1L
  df_2 <- length(y) - length(sizes)
  between <- sum(sizes*(means - mean(deviations))^2)/df_1
  within <- sum((deviations - means[grp])^2)/df_2
  statistic <- between/within
  if (within == 0) {
    if (between == 0) statistic <- NA_real_
    .dmar_warn(
      "Absolute deviations have zero within-group variance.",
      "error_variance_zero"
    )
  }
  .as_dmar_tbl(data.frame(
    statistic = statistic, df_1 = df_1, df_2 = df_2,
    p_value = stats::pf(statistic, df_1, df_2, lower.tail = FALSE),
    N = length(y), n_groups = length(sizes), center = center
  ))
}

# Resolve response and group together so that the same observations and
# missing-data policy apply to both variance tests and both interfaces.
.variance_group_data <- function(x, group, data, na_action) {
  if (inherits(x, "formula")) {
    if (!is.null(group) || length(x) != 3L) {
      .dmar_refuse_argument(
        "Supply one two-sided formula or a response and group.",
        arg = c("x", "group")
      )
    }
    frame <- stats::model.frame(x, data = data, na.action = na_action)
    labels <- attr(stats::terms(frame), "term.labels")
    if (length(labels) != 1L || ncol(frame) != 2L ||
          length(attr(stats::terms(frame), "offset"))) {
      .dmar_refuse_argument(
        "The formula needs a response and one grouping variable.",
        arg = "x"
      )
    }
  } else {
    if (is.null(group) || length(x) != length(group) ||
          !is.null(dim(x)) || !is.null(dim(group)) ||
          !is.atomic(x) || !is.atomic(group)) {
      .dmar_refuse_argument(
        "Supply response and grouping vectors of the same length.",
        arg = c("x", "group")
      )
    }
    frame <- stats::model.frame(response ~ group,
      data = data.frame(response = x, group = group), na.action = na_action
    )
  }
  y <- frame[[1L]]
  grp <- frame[[2L]]
  if (!is.numeric(y) || !is.null(dim(y)) || any(!is.finite(y))) {
    .dmar_refuse_argument(
      "The retained response must be a finite numeric vector.",
      arg = "x"
    )
  }
  if (!is.atomic(grp) || !is.null(dim(grp)) || anyNA(grp)) {
    .dmar_refuse_argument("The retained group must be a complete vector.",
      arg = "group"
    )
  }
  grp <- droplevels(factor(grp))
  if (nlevels(grp) < 2L) {
    .dmar_refuse_argument("At least two groups are required.", arg = "group")
  }
  list(response = y, group = grp)
}
