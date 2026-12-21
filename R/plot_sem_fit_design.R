#' Plot RMSEA Interval Width and Power Across Sample Sizes
#'
#' Displays two design quantities on separate scales at each planned sample
#' size. The interval-width curve evaluates the interval at the assumed RMSEA.
#' The power curve uses the noncentral chi-square distribution under that
#' RMSEA and the rejection threshold under the null RMSEA.
#' The example requires the suggested package \pkg{ggplot2}.
#'
#' @param N Vector of planned sample sizes, each an integer of at least two.
#' @param df Positive integer degrees of freedom for the model.
#' @param true_rmsea Assumed population RMSEA, a nonnegative number.
#' @param null_rmsea RMSEA under the null hypothesis, zero by default.
#' @param conf_level Confidence level for the two-sided RMSEA interval.
#' @param alpha_level Significance level for the one-sided power calculation.
#' @details Both curves use \eqn{N - 1} as the sample multiplier, as in
#'   \code{\link{ci_rmsea}} and \code{\link{ss_power_sem}}. Power is for
#'   detecting worse fit when the assumed RMSEA exceeds the null, and
#'   better fit when it is smaller. At equality the rejection probability
#'   is the nominal significance level. The interval width is the same
#'   plug-in design quantity used in \code{\link{ss_aipe_rmsea}}. It is
#'   evaluated at the assumed RMSEA, without averaging over future samples.
#' @return A ggplot with the numeric design data in its \code{data} component.
#'   The \code{quantity} column identifies each curve and \code{value} gives
#'   its height at the sample size in \code{N}.
#' @references Lin, T.-Y., & Weng, L.-J. (2014). Graphical extension of
#'   sample size planning with AIPE on RMSEA using R. \emph{Structural
#'   Equation Modeling, 21}, 482--490. \doi{10.1080/10705511.2014.915380}
#' @examples
#' plot_sem_fit_design(seq(100, 500, 50), df = 24, true_rmsea = 0.05)
#' @export
plot_sem_fit_design <- function(N, df, true_rmsea, null_rmsea = 0,
                                conf_level = 0.90, alpha_level = 0.05) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    .dmar_refuse("Install ggplot2 to plot the RMSEA design.",
                 "package_required", package = "ggplot2")
  }
  if (!is.numeric(N) || !length(N) || any(!is.finite(N)) ||
        any(N < 2 | N != floor(N))) {
    .dmar_refuse_argument("'N' must contain integer sample sizes of 2 or more.",
                          arg = "N")
  }
  .sem_scalar(df, "df", 1, integer = TRUE)
  .sem_scalar(true_rmsea, "true_rmsea", 0)
  .sem_scalar(null_rmsea, "null_rmsea", 0)
  .dmar_check_conf_level(conf_level)
  .dmar_check_alpha_level(alpha_level)
  N <- sort(unique(N))
  width <- vapply(N, function(n) {
    ci <- ci_rmsea(rmsea = true_rmsea, df = df, N = n, conf_level = conf_level)
    diff(ci[["value"]][match(c("ci_lower", "ci_upper"), ci[["term"]])])
  }, numeric(1))
  power <- .sem_rmsea_power(N, df, null_rmsea, true_rmsea, alpha_level)
  labels <- c("RMSEA interval width", "Power")
  design <- data.frame(
    N = rep(N, 2L), value = c(width, power),
    quantity = factor(rep(labels, each = length(N)), levels = labels)
  )
  value <- NULL # Column resolved in the ggplot data.
  g <- ggplot2::ggplot(design, ggplot2::aes(x = N, y = value))
  if (length(N) > 1L) g <- g + ggplot2::geom_line()
  g + ggplot2::geom_point() +
    ggplot2::facet_wrap(~quantity, ncol = 1L, scales = "free_y") +
    ggplot2::labs(
      x = "Sample size", y = NULL,
      subtitle = sprintf(
        "df = %s, assumed RMSEA = %g, null RMSEA = %g, N - 1 convention",
        df, true_rmsea, null_rmsea
      ),
      caption = sprintf("Confidence level %g%%, one-sided alpha %g",
                        100*conf_level, alpha_level)
    ) + ggplot2::theme_minimal()
}
