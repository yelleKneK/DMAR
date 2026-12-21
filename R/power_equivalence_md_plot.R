#' Plot TOST Equivalence-Test Power Curves Over a Range of True Differences
#'
#' For each sample size in \code{n_per_treatment}, draws power as a function of
#' the true
#' mean difference (or ratio, on the log scale), evaluated at 201 equally
#' spaced points across the equivalence interval. Returns a \pkg{ggplot2}
#' object; the underlying numerical grid is attached as
#' \code{attr(<plot>, "power_grid")}.
#'
#' @param alpha_level Type I error rate for each of the two one-sided tests.
#' @param logscale Logical. If \code{TRUE}, the means are compared on the
#'   logarithmic scale.
#' @param lower_bound Lower limit of the equivalence interval on the
#'   original scale, as in \code{\link{power_equivalence_md}}: a ratio when
#'   \code{logscale = TRUE}, a difference otherwise.
#' @param upper_bound Upper limit of the equivalence interval on the
#'   original scale: a ratio when \code{logscale = TRUE}, a difference
#'   otherwise.
#' @param true_sd \eqn{\sqrt{\mathrm{error\ variance}}}.
#' @param n_per_treatment Vector of sample sizes, each the number of
#'   subjects who receive each treatment (the size of each group in a
#'   parallel design; every subject in a crossover design), as in
#'   \code{\link{power_equivalence_md}}. One curve is drawn per element.
#' @param df_error Vector of error degrees of freedom for \code{true_sd},
#'   the same length as \code{n_per_treatment}.
#' @param title Optional plot title (default \code{"Power of TOST"}).
#' @param subtitle Optional subtitle (typically a reference like
#'   \code{"Phillips, Figure 3"}).
#'
#' @return A \code{ggplot} object. The 201-row power grid (column 1,
#'   \code{true_effect}: the true effect on the original scale, a ratio when
#'   \code{logscale = TRUE} and a difference otherwise, from
#'   \code{lower_bound} to \code{upper_bound}; remaining columns: power for
#'   each element of \code{n_per_treatment}, labeled \code{n=<size>}) is
#'   attached as \code{attr(<plot>, "power_grid")}.
#'
#' @references
#' Diletti, E., Hauschke, D., & Steinijans, V. W. (1991). Sample size
#'   determination of bioequivalence assessment by means of confidence
#'   intervals. \emph{International Journal of Clinical Pharmacology, Therapy
#'   and Toxicology, 29}(1), 1--8.
#'
#' Kelley, K. (2007a). Confidence intervals for standardized effect
#'   sizes: Theory, application, and implementation. \emph{Journal of
#'   Statistical Software, 20}(8), 1--24. \doi{10.18637/jss.v020.i08}
#'
#' Kelley, K. (2007b). Methods for the behavioral, educational, and
#'   social sciences: An R package. \emph{Behavior Research Methods,
#'   39}(4), 979--984. \doi{10.3758/BF03192993}
#'
#' Phillips, K. F. (1990). Power of the two one-sided tests procedure in
#'   bioequivalence. \emph{Journal of Pharmacokinetics and Biopharmaceutics,
#'   18}(2), 137--144. \doi{10.1007/BF01063556}
#'
#' Schuirmann, D. J. (1987). A comparison of the two one-sided tests
#'   procedure and the power approach for assessing the equivalence of
#'   average bioavailability. \emph{Journal of Pharmacokinetics and
#'   Biopharmaceutics, 15}(6), 657--680.
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @note See the legacy \code{MBESS} package (Kelley, 2007a, 2007b) for
#'   additional details and discussion.
#'
#' @seealso \code{\link{power_equivalence_md}},
#'   \code{\link{power_density_equivalence_md}}
#'
#' @examples
#' # One curve per sample size, showing power against the true mean
#' # difference. The seven sample sizes are the ones behind Figure 3 of
#' # Phillips, 1990, so the figure reproduces that one; every curve
#' # evaluates the power integral at 201 true differences.
#' n <- c(9, 12, 18, 24, 30, 40, 60)
#' df_err <- c(7, 10, 16, 22, 28, 38, 58)
#' fig <- power_equivalence_md_plot(
#'   alpha_level = 0.05, logscale = FALSE,
#'   lower_bound = -0.2, upper_bound = 0.2, true_sd = 0.20,
#'   n_per_treatment = n, df_error = df_err,
#'   subtitle = "Phillips Figure 3"
#' )
#' fig
#'
#' # The numbers behind the curves travel with the figure, so a particular
#' # power value can be read off rather than eyeballed. The first column,
#' # true_effect, is the true difference and the remaining columns give power,
#' # one column per sample size. Power is highest where the true difference
#' # is zero.
#' power_grid <- attr(fig, "power_grid")
#' power_grid[which.min(abs(power_grid[, "true_effect"])), ]
#'
#' # Figure 1c of Diletti et al., 1991, is the same idea on the log scale,
#' # where the equivalence limits are the 0.80 to 1.25 ratio bounds used
#' # in bioequivalence work, given as ratios.
#' n_d <- c(8, 12, 18, 24, 30, 40, 60)
#' df_err_d <- c(6, 10, 16, 22, 28, 38, 58)
#' power_equivalence_md_plot(
#'   alpha_level = 0.05, logscale = TRUE,
#'   lower_bound = 0.8, upper_bound = 1.25, true_sd = 0.20,
#'   n_per_treatment = n_d, df_error = df_err_d,
#'   subtitle = "Diletti, Figure 1c"
#' )
#'
#' @keywords hplot design
#'
#' @family equivalence testing
#' @family plotting
#'
#' @export
#' @import stats
power_equivalence_md_plot <- function(alpha_level, logscale, lower_bound,
                                      upper_bound, true_sd, n_per_treatment,
                                      df_error, title = NULL,
                                      subtitle = NULL) {
  if (!missing(alpha_level)) .dmar_check_alpha_level(alpha_level)
  .dmar_check_numbers("power_equivalence_md_plot", c(
    "lower_bound",
    "upper_bound", "true_sd"
  ), required = c(
    "lower_bound", "upper_bound",
    "true_sd"
  ))
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    .dmar_refuse(
      c(
        "Package 'ggplot2' is required for power_equivalence_md_plot(). ",
        "Install with install.packages(\"ggplot2\")."
      ),
      "package_required",
      package = "ggplot2"
    )
  }
  if (length(n_per_treatment) != length(df_error)) {
    .dmar_refuse_argument(
      "'n_per_treatment' and 'df_error' must have the same length.",
      arg = c("n_per_treatment", "df_error")
    )
  }
  # Inside the function the sizes are n, the symbol of the figure's legend
  # and of the labels of the attached grid ("n=24").
  n <- n_per_treatment

  nn <- length(n)
  n_grid <- 201L
  delta <- (upper_bound - lower_bound)/(n_grid - 1L)
  diffs <- lower_bound + delta*(0:(n_grid - 1L))

  # Compute power[n_i, diff_j], one row per sample size.
  power_array <- matrix(NA_real_,
    nrow = nn, ncol = n_grid,
    dimnames = list(paste0("n=", n), NULL)
  )
  for (i in seq_len(nn)) {
    for (j in seq_len(n_grid)) {
      power_array[i, j] <- power_equivalence_md(
        alpha_level = alpha_level, logscale = logscale,
        lower_bound = lower_bound, upper_bound = upper_bound,
        true_effect = diffs[j], true_sd = true_sd,
        n_per_treatment = n[i], df_error = df_error[i]
      )[["value"]]
    }
  }

  long <- data.frame(
    true_effect = rep(diffs, each = nn),
    n = factor(rep(n, times = n_grid), levels = sort(unique(n))),
    power = as.numeric(power_array),
    stringsAsFactors = FALSE
  )

  x_label <- if (logscale) {
    "Ratio of test to reference"
  } else {
    "Difference of test and reference"
  }

  p <- ggplot2::ggplot(long, ggplot2::aes(
    x = .data[["true_effect"]],
    y = .data[["power"]],
    group = .data[["n"]], color = .data[["n"]]
  )) +
    ggplot2::geom_hline(
      yintercept = c(0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9),
      color = "grey85", linewidth = 0.3
    ) +
    ggplot2::geom_line(linewidth = 0.7) +
    ggplot2::scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, by = 0.1)
    ) +
    ggplot2::scale_x_continuous(limits = c(lower_bound, upper_bound)) +
    ggplot2::labs(
      title = if (is.null(title)) "Power of TOST" else title,
      subtitle = subtitle,
      x = x_label,
      y = "Power",
      color = "n",
      caption = sprintf(
        "Equivalence: (%g, %g)   true_sd = %g",
        lower_bound, upper_bound, true_sd
      )
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank()
    )

  # Attach numeric grid as documented (column 1 = the true effects; rest =
  # power per n).
  out_grid <- cbind(true_effect = diffs, t(power_array))
  colnames(out_grid) <- c("true_effect", paste0("n=", n))
  attr(p, "power_grid") <- out_grid

  p
}
