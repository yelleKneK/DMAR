# Suppress R CMD CHECK notes for ggplot2 aes() column references.
if (getRversion() >= "2.15.1") {
  utils::globalVariables(c("x", "density", "group"))
}

# Visualize a standardized mean difference with overlapping distributions.
#' Visualize a Standardized Mean Difference With Overlapping Distributions
#'
#' Plots two normal distributions separated by the standardized mean
#' difference (\emph{d}). The plot includes a
#' confidence interval for the population effect size and sample size
#' annotations, both shown by default.
#'
#' @param smd The standardized mean difference (Cohen's \emph{d}).
#' @param n_1 Sample size for Group 1.
#' @param n_2 Sample size for Group 2.
#' @param group_1 Raw data for Group 1. When provided, \code{smd}, \code{n_1},
#'   and \code{n_2} are computed from the data.
#' @param group_2 Raw data for Group 2.
#' @param conf_level Nominal confidence level for the interval (default
#'   \code{0.95}).
#'   A numeric level must be greater than 0 and less than 1.
#' @param interval A precomputed \code{ci_smd()} or \code{ci_smd_c()}
#'   table, or two finite ordered limits accompanying a supplied estimate.
#'   A table supplies its estimate and nominal confidence level. For
#'   numeric limits, supply the confidence level used to obtain them.
#' @param smd_c A control-standardized difference, numeric or returned by
#'   \code{smd_c()}. Group 1 is treatment, group 2 control. If a confidence
#'   interval is requested with sample sizes it uses \code{ci_smd_c()}.
#'   Both illustrative normal curves use one control-group SD.
#' @param show_ci Logical. If \code{TRUE} (the default), a confidence interval
#'   for the population standardized mean difference is displayed beneath the
#'   distributions. Requires both \code{n_1} and \code{n_2}.
#' @param show_n Logical. If \code{TRUE} (the default), per-group sample sizes
#'   are annotated on the plot.
#' @param title Optional character string for the plot title. Defaults to
#'   \code{"Standardized Mean Difference"}.
#' @param group_labels Character vector of length 2 giving labels for the two
#'   groups. Defaults to \code{c("Group 1", "Group 2")}.
#' @param palette Character string naming the color palette used when
#'   \code{colors} is \code{NULL}. Defaults to \code{"okabe_ito"}, base R's
#'   colorblind-safe Okabe--Ito palette; \code{"tableau"} is also available.
#' @param colors Optional character vector of length 2 giving fill colors for
#'   the two groups. When \code{NULL} (the default), the first two colors of
#'   \code{palette} are used.
#'
#' @details
#' Two unit-variance normal distributions are drawn, centered at 0
#' (Group 2 / reference) and \emph{d} (Group 1 / focal). The semi-transparent
#' fills make the overlap visible, giving a direct visual impression of how much
#' the distributions differ.
#'
#' When \code{show_ci = TRUE} and both \code{n_1} and \code{n_2} are available,
#' the function calls \code{\link{ci_smd}} to compute the noncentral \emph{t}
#' based confidence interval and displays it as a horizontal bar beneath the
#' curves. A filled dot marks the point estimate and vertical caps mark the
#' confidence bounds.
#'
#' @return A \code{ggplot2} object that can be further customized with standard
#'   \pkg{ggplot2} layers, scales, and themes.
#'
#' @note Requires \pkg{ggplot2} (listed in \code{Suggests}). Install it with
#'   \code{install.packages("ggplot2")} if needed.
#'
#' @references
#' Cohen, J. (1988). \emph{Statistical power analysis for the behavioral
#'   sciences} (2nd ed.). Hillsdale, NJ: Lawrence Erlbaum.
#'
#' Kelley, K. (2007). Confidence intervals for standardized effect
#'   sizes: Theory, application, and implementation. \emph{Journal of
#'   Statistical
#'   Software, 20}(8), 1--24. \doi{10.18637/jss.v020.i08}
#'
#' @seealso \code{\link{smd}}, \code{\link{ci_smd}}, \code{\link{plot_ci}},
#'   \code{\link{plot_R2}}
#'
#' @examples
#' # From a known standardized mean difference and the two sample sizes:
#' # the two curves, the interval beneath them, and the sample sizes in
#' # the corner are the default display.
#' plot_smd(smd = 0.50, n_1 = 50, n_2 = 50)
#'
#' # From raw data, where the standardized mean difference and both
#' # sample sizes are taken from the data. The d annotation here reports
#' # the sample value rather than a supplied one, and the group labels
#' # and the title are the reader's own.
#' set.seed(113)
#' g1 <- rnorm(40, mean = 0.6, sd = 1)
#' g2 <- rnorm(40, mean = 0.0, sd = 1)
#' plot_smd(
#'   group_1 = g1, group_2 = g2,
#'   group_labels = c("Treatment", "Control"),
#'   title = "Treatment Effect on Reading Scores"
#' )
#'
#' # Without the confidence interval or the sample size annotations, the
#' # figure is the two curves alone.
#' plot_smd(smd = 0.80, show_ci = FALSE, show_n = FALSE)
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @keywords hplot
#'
#' @family plotting
#' @family confidence intervals for effect sizes
#'
#' @export
plot_smd <- function(smd = NULL, n_1 = NULL, n_2 = NULL,
                     group_1 = NULL, group_2 = NULL,
                     conf_level = 0.95,
                     show_ci = TRUE, show_n = TRUE,
                     title = NULL,
                     group_labels = c("Group 1", "Group 2"),
                     palette = "okabe_ito",
                     colors = NULL, interval = NULL, smd_c = NULL) {
  level_given <- !missing(conf_level)
  .dmar_check_conf_level(conf_level)
  .dmar_check_numbers("plot_smd", c("smd", "n_1", "n_2"))

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    .dmar_refuse(
      c(
        "Package 'ggplot2' is required for plot_smd(). ",
        "Install it with install.packages(\"ggplot2\")."
      ),
      "package_required",
      package = "ggplot2"
    )
  }

  if (is.null(colors)) colors <- .dmar_palette(2, palette = palette)

  control_scale <- !is.null(smd_c)
  if (inherits(interval, "data.frame")) {
    if (!is.null(smd) || !is.null(smd_c) || !is.null(group_1) || !is.null(
      group_2
    )) {
      .dmar_refuse_argument("A fitted interval supplies its own estimate.",
        arg = "interval"
      )
    }
    if (inherits(interval, "dmar_tbl")) interval <- .dmar_verified_result(
      interval
    )
    contrast <- intersect(c("smd", "smd_c"), interval$term)
    required <- c("ci_lower", contrast, "ci_upper")
    if (length(contrast) != 1L || !all(c("term", "value") %in% names(
      interval
    )) ||
      anyNA(interval$term) ||
      !all(vapply(
        required, function(term) sum(interval$term == term) == 1L,
        TRUE
      ))) {
      .dmar_refuse_argument(
        "Supply an interval with an smd or smd_c estimate and both limits.",
        arg = "interval"
      )
    }
    level <- attr(interval, "conf_level", exact = TRUE)
    if (is.null(level) && !level_given) {
      .dmar_refuse_argument(
        "Supply the confidence level for this interval table.",
        arg = "conf_level"
      )
    }
    if (!is.null(level)) {
      .dmar_check_conf_level(level)
      if (level_given && !isTRUE(all.equal(conf_level, level))) {
        .dmar_refuse_argument(
          "The supplied confidence level differs from the fitted interval.",
          arg = "conf_level"
        )
      }
      conf_level <- level
    }
    control_scale <- contrast == "smd_c"
    smd <- interval$value[match(contrast, interval$term)]
    if (!is.numeric(smd) || !is.finite(smd)) {
      .dmar_refuse_argument(
        "The interval table requires a finite numeric estimate.",
        arg = "interval"
      )
    }
    interval <- interval$value[match(c("ci_lower", "ci_upper"), interval$term)]
  } else if (control_scale) {
    if (!is.null(smd) || !is.null(group_1) || !is.null(group_2)) {
      .dmar_refuse_argument(
        "Supply a single source for the standardized difference.",
        arg = "smd_c"
      )
    }
    if (inherits(smd_c, "dmar_tbl")) {
      fit <- .dmar_verified_result(smd_c)
      smd_c <- fit$value[fit$term == "smd_c"]
    }
    if (!is.numeric(smd_c) || length(smd_c) != 1L || !is.finite(smd_c)) {
      .dmar_refuse_argument(
        "smd_c must give one finite control-standardized difference.",
        arg = "smd_c"
      )
    }
    smd <- smd_c
  }
  if (!is.null(interval) && (
    !is.numeric(interval) || length(interval) != 2L ||
      any(!is.finite(interval)) || interval[1L] > interval[2L]
  )) {
    .dmar_refuse_argument(
      "The plotted interval requires two ordered finite endpoints.",
      arg = "interval"
    )
  }
  # ---------- Compute d and sample sizes ----------
  if (!is.null(group_1) && !is.null(group_2)) {
    if (!is.null(smd)) {
      .dmar_warn(
        "Both raw data and 'smd' supplied; computing from the data.",
        "result_qualified"
      )
    }
    n_1 <- length(group_1)
    n_2 <- length(group_2)
    d_result <- DMAR::smd(group_1 = group_1, group_2 = group_2)
    d <- d_result[["value"]][1]
  } else if (!is.null(smd)) {
    d <- smd
  } else {
    .dmar_refuse_argument(c(
      "Provide either raw data (group_1, group_2) or a standardized ",
      "mean difference (smd)."
    ), arg = NULL)
  }

  # ---------- Compute CI ----------
  ci_lower <- ci_upper <- NULL
  if (show_ci) {
    if (!is.null(interval)) {
      ci_lower <- interval[1L]
      ci_upper <- interval[2L]
    } else if (!is.null(n_1) && !is.null(n_2)) {
      ci_result <- if (control_scale) {
        ci_smd_c(smd_c = d, n_E = n_1, n_C = n_2, conf_level = conf_level)
      } else {
        ci_smd(smd = d, n_1 = n_1, n_2 = n_2, conf_level = conf_level)
      }
      ci_lower <- ci_result[["value"]][ci_result[["term"]] == "ci_lower"]
      ci_upper <- ci_result[["value"]][ci_result[["term"]] == "ci_upper"]
    } else {
      .dmar_warn(
        "Cannot compute CI without n_1 and n_2; suppressing CI.",
        "result_qualified"
      )
      show_ci <- FALSE
    }
  }

  # ---------- Distribution data ----------
  x_lo <- min(-4, d - 4)
  x_hi <- max(4, d + 4)
  x_seq <- seq(x_lo, x_hi, length.out = 500)

  curve_df <- data.frame(
    x = rep(x_seq, 2),
    density = c(
      dnorm(x_seq, mean = 0, sd = 1),
      dnorm(x_seq, mean = d, sd = 1)
    ),
    group = factor(
      rep(c(group_labels[2], group_labels[1]), each = length(x_seq)),
      levels = group_labels
    )
  )

  # ---------- Layout constants ----------
  y_peak <- dnorm(0)
  y_d_lab <- -0.030
  y_ci <- -0.070
  y_ci_lab <- -0.105
  y_bottom <- if (show_ci) -0.135 else -0.060

  # ---------- Core plot ----------
  p <- ggplot2::ggplot(
    curve_df,
    ggplot2::aes(x = x, y = density, fill = group)
  ) +
    ggplot2::geom_area(alpha = 0.40, position = "identity", color = NA) +
    ggplot2::geom_line(
      ggplot2::aes(color = group),
      linewidth = 0.6, show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(
      values = stats::setNames(colors, group_labels), name = NULL
    ) +
    ggplot2::scale_color_manual(
      values = stats::setNames(colors, group_labels), guide = "none"
    )

  # Dashed mean lines
  p <- p +
    ggplot2::geom_vline(
      xintercept = 0, linetype = "dashed",
      color = colors[2], alpha = 0.6, linewidth = 0.4
    ) +
    ggplot2::geom_vline(
      xintercept = d, linetype = "dashed",
      color = colors[1], alpha = 0.6, linewidth = 0.4
    )

  # ---------- d annotation ----------
  d_label <- paste0("italic(d) == ", format(round(d, 3), nsmall = 3))
  p <- p +
    ggplot2::annotate("text",
      x = d/2, y = y_d_lab,
      label = d_label, parse = TRUE,
      size = 4, color = "grey20"
    )

  # ---------- CI bar ----------
  if (show_ci) {
    # The level as it is (97.5, not 98), as every displayed level is
    # written (.format_conf_pct()).
    ci_text <- paste0(
      .format_conf_pct(conf_level), "% CI [",
      format(round(ci_lower, 3), nsmall = 3), ", ",
      format(round(ci_upper, 3), nsmall = 3), "]"
    )
    p <- p +
      # Horizontal line
      ggplot2::annotate("segment",
        x = ci_lower, xend = ci_upper, y = y_ci, yend = y_ci,
        linewidth = 0.7, color = "grey30"
      ) +
      # Point estimate dot
      ggplot2::annotate("point",
        x = d, y = y_ci, size = 2.5, shape = 16, color = "grey10"
      ) +
      # Left cap
      ggplot2::annotate("segment",
        x = ci_lower, xend = ci_lower,
        y = y_ci - 0.008, yend = y_ci + 0.008,
        linewidth = 0.5, color = "grey30"
      ) +
      # Right cap
      ggplot2::annotate("segment",
        x = ci_upper, xend = ci_upper,
        y = y_ci - 0.008, yend = y_ci + 0.008,
        linewidth = 0.5, color = "grey30"
      ) +
      # Label
      ggplot2::annotate("text",
        x = (ci_lower + ci_upper)/2, y = y_ci_lab,
        label = ci_text, size = 3.3, color = "grey30"
      )
  }

  # ---------- Sample-size annotation ----------
  if (show_n && !is.null(n_1) && !is.null(n_2)) {
    n_label <- paste0("italic(n)[1] == ", n_1, "~~~italic(n)[2] == ", n_2)
    p <- p +
      ggplot2::annotate("text",
        x = x_hi - 0.3, y = y_peak*0.95,
        label = n_label, parse = TRUE, size = 3.5,
        hjust = 1, color = "grey40"
      )
  }

  # ---------- Theme ----------
  if (is.null(title)) title <- if (control_scale) {
    "Mean Difference in Control-Group SD Units"
  } else {
    "Standardized Mean Difference"
  }
  if (control_scale) {
    p <- p + ggplot2::labs(
      caption = "Both reference curves use the control-group SD."
    )
  }

  p <- p +
    ggplot2::labs(title = title, x = "Standardized Scale", y = NULL) +
    ggplot2::coord_cartesian(
      ylim = c(y_bottom, y_peak*1.08), clip = "off"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
    )

  p
}
