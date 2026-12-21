utils::globalVariables(".data")

#' Plot Prior, Likelihood and Posterior for a Bayesian t Analysis
#'
#' Draw all three curves on the standardized effect scale of an existing
#' one-sample, paired, or pooled-independent Bayesian t result.
#' @param x A fitted result from \code{\link{bayes_one_sample_t}},
#'   \code{\link{bayes_paired_t}}, or \code{\link{bayes_independent_t}}.
#' @param xlim Optional pair of increasing finite limits on standardized effect.
#' @details The likelihood of the observed t statistic is plotted as a
#'   density over the effect. Its normalizing integral is the mean of the
#'   square root of a chi-square variable divided by its degrees of freedom
#'   (with the ratio inside the square root), divided by the square root
#'   of the effective sample size. The posterior ordinate comes directly
#'   from the fitted numerical integration. The plotted range can omit
#'   probability in the tails.
#' @return A ggplot whose data contain standardized effect, curve and density.
#' @examples
#' fit <- bayes_one_sample_t(c(1.3, 2.1, 1.4, 2.3, 1.6),
#'   prior_mean = .2,
#'   prior_sd = .4
#' )
#' plot_bayes_t(fit)
#' @export
plot_bayes_t <- function(x, xlim = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    .dmar_refuse("Install 'ggplot2' to plot the analysis.", "package_required",
      package = "ggplot2"
    )
  }
  x <- .dmar_verified_result(x)
  posterior <- attr(x, "posterior", exact = TRUE)
  family <- attr(x, "prior_family", exact = TRUE)
  if (is.null(posterior) || is.null(family) || !family %in% c(
    "normal",
    "cauchy"
  )) {
    .dmar_refuse_argument("Supply a fitted Bayesian t result.", arg = "x")
  }
  value <- stats::setNames(x$value, x$term)
  n <- if ("N" %in% names(value)) value[["N"]] else 1/(1/value[[
    "n_1"
  ]] + 1/value[["n_2"]])
  m <- value[["prior_location"]]
  s <- value[["prior_scale"]]
  t <- value[["t_value"]]
  df <- value[["df"]]
  quantile <- if (family == "normal") stats::qnorm else stats::qcauchy
  prior <- if (family == "normal") stats::dnorm else stats::dcauchy
  if (is.null(xlim)) {
    xlim <- range(quantile(c(0.05, 0.95), m, s), value[c(
      "standardized_credible_lower",
      "standardized_credible_upper"
    )], (t + c(-4, 4)*sqrt(1 + t^2/(2*df)))/sqrt(n))
  }
  if (!is.numeric(xlim) || length(xlim) != 2L || any(!is.finite(xlim)) || xlim[
    1L
  ] >= xlim[2L]) {
    .dmar_refuse_argument("Supply two increasing finite plot limits.",
      arg = "xlim"
    )
  }
  grid <- seq(xlim[1], xlim[2], length.out = 401L)
  # Include the fitted integration points so narrow posterior peaks stay
  # visible.
  keep <- posterior$delta >= xlim[1] & posterior$delta <= xlim[2]
  knots <- posterior$delta[keep]
  if (length(knots) > 401L) knots <- knots[round(seq(1, length(knots),
                                             length.out = 401L
                                           ))]
  grid <- sort(unique(c(grid, knots)))
  y <- stats::approx(posterior$delta, posterior$density,
    xout = grid, yleft = 0,
    yright = 0
  )$y
  frame <- data.frame(delta = rep(grid, 3L), curve = factor(rep(
    c(
      "Prior",
      "Likelihood", "Posterior"
    ),
    each = length(grid)
  ), levels = c("Prior", "Likelihood", "Posterior")), density = c(
    prior(grid, m, s),
    .nc_t_density(t, df, grid*sqrt(n))*sqrt(n)/.chi_mean_factor(df), y
  ))
  ggplot2::ggplot(frame, ggplot2::aes(
    x = .data[["delta"]], y = .data[["density"]],
    colour = .data[["curve"]]
  )) +
    ggplot2::geom_line() +
    ggplot2::labs(
      x = "Standardized effect",
      y = "Density", colour = NULL
    )
}
