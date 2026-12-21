# Internal: resolve which IDs to plot from one-of {ids, n_random, pct_random}.
.resolve_ids <- function(unique_ids, ids, n_random, pct_random) {
  spec_count <- sum(!is.null(ids), !is.null(n_random), !is.null(pct_random))
  if (spec_count > 1L) {
    .dmar_refuse_argument(
      "Specify at most one of 'ids', 'n_random', or 'pct_random'.",
      arg = c("ids", "n_random", "pct_random")
    )
  }

  if (!is.null(ids)) {
    missing_ids <- setdiff(ids, unique_ids)
    if (length(missing_ids) > 0L) {
      .dmar_refuse_argument(c(
        "ID(s) not present in the data: ",
        paste(missing_ids, collapse = ", "), "."
      ), arg = NULL)
    }
    return(ids)
  }

  if (!is.null(n_random)) {
    n_random <- .dmar_check_count(n_random, "n_random", max = length(
      unique_ids
    ))
    return(unique_ids[sample.int(length(unique_ids), n_random)])
  }

  if (!is.null(pct_random)) {
    if (!is.numeric(pct_random) || length(pct_random) != 1L ||
          !is.finite(pct_random) || pct_random <= 0 || pct_random > 100) {
      .dmar_refuse_argument(
        "'pct_random' must be a single number in (0, 100].",
        arg = "pct_random"
      )
    }
    pct <- if (pct_random > 1) pct_random/100 else pct_random
    n <- ceiling(length(unique_ids)*pct)
    return(unique_ids[sample.int(length(unique_ids), n)])
  }

  unique_ids
}


# Visualize observed individual trajectories in a longitudinal context
#' Visualize Observed Individual Trajectories in a Longitudinal Data Set
#'
#' Plots one trajectory per subject from a long-format data frame, optionally
#' colored by a grouping variable, and optionally faceted into one panel per
#' subject. Returns a \pkg{ggplot2} object that can be further customized.
#'
#' @param data A long-format \code{data.frame} (one row per subject-occasion).
#' @param id Character. Column name in \code{data} identifying the subject.
#' @param time Character. Column name for the time / occasion variable
#'   (the \emph{x} axis).
#' @param outcome Character. Column name for the outcome / score variable
#'   (the \emph{y} axis).
#' @param group Optional character. Column name for a grouping variable used
#'   to color the trajectories (and panels, if faceted).
#' @param ids Optional vector of subject IDs to plot.
#' @param n_random Optional integer; randomly sample this many subjects.
#' @param pct_random Optional numeric; sample this percentage of subjects.
#'   Values \eqn{\leq 1} are interpreted as proportions; values
#'   \eqn{> 1} as percentages. At most one of \code{ids}, \code{n_random},
#'   or \code{pct_random} may be supplied.
#' @param facet Logical. If \code{TRUE}, draw one panel per subject via
#'   \code{\link[ggplot2]{facet_wrap}}. If \code{FALSE} (default), overlay all
#'   trajectories in one panel.
#' @param nrow,ncol Optional integers passed to \code{facet_wrap()} when
#'   \code{facet = TRUE}.
#' @param show_points Logical. If \code{TRUE} (default), draw the observed
#'   points as well as the connecting lines.
#' @param point_size Size of the observed points (default \code{1.5}).
#' @param linewidth Line width for the connecting segments (default \code{0.5}).
#' @param alpha Transparency for points and lines (default \code{0.7}).
#' @param palette Character string naming the color palette used to color the
#'   trajectories when \code{group} is a discrete (factor, character, or
#'   logical) variable. Defaults to \code{"okabe_ito"}, base R's
#'   colorblind-safe Okabe--Ito palette; \code{"tableau"} is also available.
#'   Ignored when \code{group} is \code{NULL} or numeric.
#' @param title,xlab,ylab Optional plot labels. Sensible defaults are taken
#'   from \code{outcome} and \code{time} when these are \code{NULL}.
#' @param seed Optional integer random seed used when
#'   \code{n_random} or \code{pct_random} is supplied. Defaults to
#'   \code{NULL}, under which the subjects are sampled from, and
#'   advance, the current random number stream; supply an integer for
#'   reproducible subject sampling, which is set for the call only, the
#'   caller's random number state being restored when it returns.
#'
#' @return A \code{ggplot} object.
#'
#' @details
#' The function reworks the original \code{vit()} (visualize individual
#' trajectories) function to return a single \pkg{ggplot2} object instead
#' of producing graphical side effects. Saving is handled by the user via
#' \code{\link[ggplot2]{ggsave}}; multi-page output via faceting and
#' \code{\link[ggplot2]{facet_wrap}}'s \code{nrow}/\code{ncol}.
#'
#' @note Requires \pkg{ggplot2} (a \code{Suggests} dependency).
#'
#' @seealso \code{\link{plot_trajectories_fitted}} for plotting observed
#'   trajectories together with a fitted multilevel model's predictions.
#'
#' @examples
#' # The Orthodont data from nlme: 27 children, 4 measurements each.
#' d <- nlme::Orthodont
#'
#' # Overlay all trajectories, colored by sex.
#' plot_trajectories(d,
#'   id = "Subject", time = "age",
#'   outcome = "distance", group = "Sex"
#' )
#'
#' # One panel per child, for six children drawn at random, few enough
#' # that the figure is quick to draw; drop n_random to get a panel for
#' # every child. The seed makes the draw reproducible, and the session's
#' # generator state is left as it was.
#' plot_trajectories(d,
#'   id = "Subject", time = "age",
#'   outcome = "distance",
#'   n_random = 6, facet = TRUE, ncol = 3,
#'   seed = 113
#' )
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @keywords hplot
#'
#' @family plotting
#'
#' @export
plot_trajectories <- function(data, id, time, outcome,
                              group = NULL,
                              ids = NULL,
                              n_random = NULL,
                              pct_random = NULL,
                              facet = FALSE,
                              nrow = NULL,
                              ncol = NULL,
                              show_points = TRUE,
                              point_size = 1.5,
                              linewidth = 0.5,
                              alpha = 0.7,
                              palette = "okabe_ito",
                              title = NULL,
                              xlab = NULL,
                              ylab = NULL,
                              seed = NULL) {
  .dmar_check_seed(seed)
  # The seed matters only when subjects are sampled. It is set for this
  # call and the caller's generator state is restored on exit.
  if (!is.null(n_random) || !is.null(pct_random)) .dmar_local_seed(seed)
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    .dmar_refuse(
      base::c(
        "Package 'ggplot2' is required. Install with install.",
        "packages(\"ggplot2\")."
      ),
      "package_required",
      package = "ggplot2"
    )
  }
  if (!is.data.frame(data)) {
    .dmar_refuse_argument(
      "'data' must be a data.frame.",
      arg = "data"
    )
  }

  # Column-name validation.
  for (col in c(id, time, outcome)) {
    if (!is.character(col) || length(col) != 1L) {
      .dmar_refuse_argument(
        base::c(
          "'id', 'time', and 'outcome' must each be a single column name ",
          "(character)."
        ),
        arg = c("id", "time", "outcome")
      )
    }
    if (!col %in% names(data)) {
      .dmar_refuse_argument(c(
        "Column '", col, "' not found in 'data'."
      ), arg = "data")
    }
  }
  if (!is.null(group)) {
    if (!is.character(group) || length(group) != 1L || !group %in% names(
      data
    )) {
      .dmar_refuse_argument(
        "'group' must be a single column name found in 'data'.",
        arg = c("group", "data")
      )
    }
  }

  .dmar_check_column_names(data, c(id, time, outcome, group))
  unique_ids <- unique(data[[id]])
  selected_ids <- .resolve_ids(unique_ids, ids, n_random, pct_random)
  data_sub <- data[data[[id]] %in% selected_ids, , drop = FALSE]

  p <- ggplot2::ggplot(
    data_sub,
    ggplot2::aes(
      x = .data[[time]], y = .data[[outcome]],
      group = .data[[id]]
    )
  )

  if (!is.null(group)) {
    p <- p + ggplot2::aes(color = .data[[group]])
    # Apply the DMAR palette only to a discrete grouping variable; a
    # numeric group keeps ggplot2's default continuous color scale.
    group_vals <- data_sub[[group]]
    if (is.factor(group_vals) || is.character(group_vals) ||
          is.logical(group_vals)) {
      p <- p + .dmar_discrete_scale(
        "colour",
        function(k) .dmar_palette(k, palette = palette)
      )
    }
  }

  if (isTRUE(show_points)) {
    p <- p + ggplot2::geom_point(alpha = alpha, size = point_size)
  }
  p <- p + ggplot2::geom_line(alpha = alpha, linewidth = linewidth)

  if (isTRUE(facet)) {
    p <- p + ggplot2::facet_wrap(
      stats::reformulate(id),
      nrow = nrow, ncol = ncol
    )
  }

  p <- p + ggplot2::labs(
    title = title,
    x     = if (is.null(xlab)) time else xlab,
    y     = if (is.null(ylab)) outcome else ylab
  ) +
    ggplot2::theme_minimal(base_size = 12)

  p
}
