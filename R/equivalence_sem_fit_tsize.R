#' T-Size RMSEA and CFI for a Single-Group Covariance Model
#'
#' Bounds population misfit using the normal-theory likelihood-ratio
#' statistics for a target model and its independence baseline.
#'
#' @param chisq Normal-theory likelihood-ratio statistic for the target model.
#' @param df Positive degrees of freedom of the target model.
#' @param N Number of independent complete observations.
#' @param baseline_chisq Normal-theory statistic for the independence model
#'   for the same observations, indicators and covariance likelihood.
#' @param p Number of observed continuous variables. The reference estimates
#'   all variances freely and fixes covariances to zero.
#' @param alpha_level One-sided error probability, default 0.05.
#' @param reference_values Logical. With \code{TRUE}, attach the adjusted
#'   reference values from Tables 1 and 2 of Yuan et al. (2016). The
#'   authors calibrated those regressions at \code{alpha_level = 0.05}.
#'
#' @details T-size RMSEA is the one-sided upper bound on the population
#' RMSEA using the \eqn{N-1} convention. T-size CFI is a conservative
#' lower bound obtained from simultaneous bounds on the target and baseline
#' noncentralities using a Bonferroni adjustment. The bounds use numerical
#' inversion of the noncentral chi-square distribution. This improves on
#' the Venables approximation used in the authors' example code. At the
#' boundary an unavailable upper or lower noncentrality is set to zero.
#' A zero denominator leaves the corresponding CFI undefined.
#'
#' The optional reference table transforms four conventional reference
#' values for each index with the published regression coefficients. These
#' are descriptive mappings. Their use requires a substantive choice of an
#' acceptable degree of misfit. The RMSEA regression used 1 to 100 df and
#' sample sizes 30 to 3000. The CFI calibration used the same range of
#' sample sizes, 2 to 10 factors, 2 to 5 items per factor and a generating
#' correlation of 0.5 for each item pair. Interpolation inside those
#' numerical ranges can still differ from a study's measurement design.
#'
#' @return A table containing the conventional index (\code{estimate}),
#'   the T-size bound (\code{bound}), its \code{direction} and the
#'   \code{conf_level}. The \code{reference_values} attribute, when
#'   requested, contains the conventional and adjusted values for each index.
#'   The adjusted value is missing outside the published numerical ranges.
#' @references Yuan, K.-H., Chan, W., Marcoulides, G. A., & Bentler, P. M.
#'   (2016). Assessing structural equation models by equivalence testing
#'   with adjusted fit indexes. \emph{Structural Equation Modeling, 23},
#'   319--330. \doi{10.1080/10705511.2015.1065414}
#' @seealso \code{\link{equivalence_rmsea}}
#' @examples
#' x <- equivalence_sem_fit_tsize(28.098, 23, 145, 502.279, 9,
#'                               reference_values = TRUE)
#' x
#' attr(x, "reference_values")
#' @export
equivalence_sem_fit_tsize <- function(chisq, df, N, baseline_chisq, p,
                                      alpha_level = 0.05,
                                      reference_values = FALSE) {
  .sem_scalar(chisq, "chisq", 0)
  .sem_scalar(df, "df", 1, integer = TRUE)
  .sem_scalar(N, "N", 2, integer = TRUE)
  .sem_scalar(baseline_chisq, "baseline_chisq", 0)
  .sem_scalar(p, "p", 2, integer = TRUE)
  .sem_probability(alpha_level, "alpha_level")
  if (alpha_level >= 0.5) {
    .dmar_refuse_argument("'alpha_level' must be less than 0.5.",
                          arg = "alpha_level")
  }
  if (!is.logical(reference_values) || length(reference_values) != 1L ||
        is.na(reference_values)) {
    .dmar_refuse_argument("'reference_values' must be TRUE or FALSE.",
                          arg = "reference_values")
  }
  if (reference_values && alpha_level != 0.05) {
    .dmar_refuse_argument("The reference regressions require alpha = 0.05.",
                          arg = "alpha_level")
  }
  if (N <= p) {
    .dmar_refuse_argument("A full-rank sample covariance requires N > p.",
                          arg = "N")
  }
  independence_df <- p*(p - 1)/2
  if (df > independence_df + p) {
    .dmar_refuse_argument("Model df exceeds the number of covariance moments.",
                          arg = "df")
  }
  rmsea_ncp <- .sem_ncp_bounds(chisq, df, 1 - 2*alpha_level)[["upper"]]
  target_ncp <- .sem_ncp_bounds(chisq, df, 1 - alpha_level)[["upper"]]
  baseline_ncp <- .sem_ncp_bounds(baseline_chisq, independence_df,
                                  1 - alpha_level)[["lower"]]
  observed_ncp <- max(0, chisq - df)
  cfi <- function(target, baseline) {
    den <- max(target, baseline, 0)
    if (den == 0) return(NA_real_)
    1 - target/den
  }
  scale <- df*(N - 1)
  out <- data.frame(term = c("rmsea", "cfi"),
                    estimate = c(sqrt(observed_ncp/scale),
                                 cfi(observed_ncp, baseline_chisq -
                                       independence_df)),
                    bound = c(sqrt(rmsea_ncp/scale),
                              cfi(target_ncp, baseline_ncp)),
                    direction = c("upper", "lower"),
                    conf_level = 1 - alpha_level)
  if (reference_values) {
    attr(out, "reference_values") <- .sem_tsize_reference(df, N, p)
  }
  .as_dmar_tbl(out)
}

# Tables 1 and 2 of Yuan et al. (2016). Each predictor is a row of
# coefficients for the four conventional reference values in column order.
.sem_tsize_reference <- function(df, N, p) {
  n <- N - 1
  d <- log(df)
  l <- log(n)
  b <- log(p*(p - 1)/2)
  rmsea <- rbind(
    c(1.34863, 2.06034, 2.84129, 2.36352),
    c(-0.51999, -0.62974, -0.54809, -0.49440),
    c(0.01925, 0.02512, 0.02296, 0.02131),
    c(-0.59811, -0.98388, -0.76005, -0.64445),
    c(0, 0.05442, 0.10229, 0.09043),
    c(0.00902, 0, 0, 0),
    c(0, -0.00005188, 0, 0),
    c(0, 0, -1.11167, -1.01634),
    c(0.01796, 0.05260, 0.04845, 0.04422)
  )
  cfi <- rbind(
    c(4.67603, 4.12132, 6.31234, 5.96633),
    c(-0.50827, -0.46285, -0.41762, -0.40425),
    c(0, 0, 0.01554, 0.01384),
    c(0.87087, 0.52478, 0, 0),
    c(-0.59613, -0.31832, 0, 0),
    c(0, 0, -0.00563, -0.00411),
    c(-1.89602, -1.74422, -1.30229, -1.20242),
    c(0.10190, 0.13042, 0.19999, 0.18763),
    c(0, -0.02360, 0, 0),
    c(0, 0, -2.17429, -2.06704),
    c(0.03729, 0.04215, 0.05342, 0.05245),
    c(0, 0, -0.01520, -0.01533)
  )
  xr <- c(1, d, d^2, l, l^2, sqrt(n), n, n^0.2, d*l)
  xc <- c(1, d, d^2, df^0.2, exp(0.2*b), b^2, l, l^2, sqrt(n), n^0.2,
          d*l, b*l)
  adjusted <- c(exp(xr %*% rmsea), -expm1(xc %*% cfi))
  in_range <- N >= 30 && N <= 3000
  eligible <- rep(c(in_range && df <= 100,
                    in_range && p >= 4 && p <= 50 && df <= 1130), each = 4)
  adjusted[!eligible] <- NA_real_
  data.frame(index = rep(c("rmsea", "cfi"), each = 4),
             conventional = c(0.01, 0.05, 0.08, 0.10, 0.99, 0.95, 0.92, 0.90),
             adjusted = adjusted)
}
