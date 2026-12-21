#' Interval for a Two-Group Treatment Effect With Unequal Covariate Slopes
#'
#' @description Estimate the difference between two fitted lines at a
#'   selected covariate value in a randomized experiment. The interval
#'   accounts for a normally distributed random covariate by the
#'   sample-variance formulas of Li, McLouth, and Delaney (2020).
#' @param data A data frame for the raw-data analysis.
#' @param outcome,treatment,covariate Names of the numeric outcome, two-group
#'   treatment, and numeric covariate columns. Complete observations on
#'   these three columns are used.
#' @param group_order Optional character vector giving two observed group
#'   labels. The contrast is the first group minus the second. The default
#'   uses the observed factor levels in their level order.
#' @param covariate_value Use the sample grand mean, one sample SD below or
#'   above that mean, a prespecified fixed point, or a known population
#'   mean. For the last case Equation 14 simplifies because the fixed
#'   point equals the population mean by design. The random sample
#'   grand mean and SD give the analysis locations for estimating the
#'   corresponding population effects.
#' @param fixed_value Covariate value for a fixed point or known population
#'   mean.
#' @param estimate For summary input, the estimated group 1 minus group 2
#'   effect at the selected point. Supply this and the corresponding
#'   residual variance, covariate variance, group sizes, and slopes.
#' @inheritParams var_ete
#' @param conf_level Nominal confidence level.
#' @details Li et al. (2020, p. 933) use an estimated standard error
#'   from their random-covariate formulas and a Student t critical value
#'   with N minus four degrees of freedom. This is an approximate interval.
#'   It assumes independent observations, random assignment, a common
#'   normal covariate distribution, and two linear regressions with equal
#'   residual variances and independent normal errors. At a prespecified
#'   fixed value the variance formula also averages over the random design.
#' @return A fitted table with interval limits, the treatment effect, its
#'   estimated standard error, the t statistic, residual df, p-value,
#'   covariate location and group counts.
#' @references Li, L., McLouth, C. J., & Delaney, H. D. (2020).
#'   Analysis of covariance in randomized experiments with heterogeneity
#'   of regression and a random covariate: The variance of the estimated
#'   treatment effect at selected covariate values.
#'   \emph{Multivariate Behavioral Research, 55}, 926--940.
#'   \doi{10.1080/00273171.2019.1693953}
#' @examples
#' ci_ete(pygmalion, "iq_8", "treatment", "iq_pre",
#'   group_order = c("Bloomer", "Control"),
#'   covariate_value = "known_population_mean", fixed_value = 100
#' )
#' @export
ci_ete <- function(data = NULL, outcome = NULL, treatment = NULL,
                   covariate = NULL, group_order = NULL,
                   covariate_value = c(
                     "sample_mean", "mean_minus_sd",
                     "mean_plus_sd", "fixed",
                     "known_population_mean"
                   ),
                   fixed_value = NULL, estimate = NULL, error_variance = NULL,
                   var_Z = NULL, n_1 = NULL, n_2 = NULL,
                   reg_coef_1 = NULL, reg_coef_2 = NULL, mean_Z = NULL,
                   conf_level = 0.95) {
  .dmar_check_conf_level(conf_level)
  covariate_value <- match.arg(covariate_value)
  finite <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  fixed <- covariate_value %in% c("fixed", "known_population_mean")
  if ((fixed && !finite(fixed_value)) || (!fixed && !is.null(fixed_value))) {
    .dmar_refuse_argument(
      "Give a finite fixed_value only for a fixed location.",
      arg = "fixed_value"
    )
  }
  if (!is.null(data)) {
    if (any(!vapply(list(
      estimate, error_variance, var_Z, n_1, n_2, reg_coef_1,
      reg_coef_2, mean_Z
    ), is.null, TRUE))) {
      .dmar_refuse_argument("Supply raw data or summary statistics.",
        arg = "data"
      )
    }
    cols <- list(outcome, treatment, covariate)
    if (!is.data.frame(data) || !all(vapply(cols, function(x) {
      is.character(x) && length(x) == 1L && !is.na(x)
    }, TRUE)) ||
      anyDuplicated(unlist(cols)) || !all(unlist(cols) %in% names(data))) {
      .dmar_refuse_argument(
        "Name distinct outcome, treatment and covariate columns.",
        arg = c("outcome", "treatment", "covariate")
      )
    }
    d <- data[stats::complete.cases(data[unlist(cols)]), unlist(cols),
      drop = FALSE
    ]
    y <- d[[outcome]]
    z <- d[[covariate]]
    g <- droplevels(factor(d[[treatment]]))
    if (!is.numeric(y) || !is.numeric(z) || any(!is.finite(c(y, z))) ||
          nlevels(g) != 2L) {
      .dmar_refuse_argument(
        "Supply finite numeric scores from two observed groups.",
        arg = "data"
      )
    }
    if (is.null(group_order)) group_order <- levels(g)
    if (!is.character(group_order) || length(group_order) != 2L ||
          !setequal(group_order, levels(g))) {
      .dmar_refuse_argument("group_order must give both observed groups once.",
        arg = "group_order"
      )
    }
    groups <- lapply(group_order, function(group) {
      i <- g == group
      x <- z[i] - mean(z[i])
      if (sum(i) <= 3L || all(x == 0)) {
        .dmar_refuse_argument(
          "Each group needs at least four cases and covariate variation.",
          arg = "data"
        )
      }
      fit <- stats::lm.fit(cbind(1, x), y[i])
      if (fit$rank < 2L) {
        .dmar_refuse_argument("A group-specific slope is not estimable.",
          arg = "data"
        )
      }
      c(
        n = sum(i), mean_z = mean(z[i]), mean_y = mean(y[i]),
        slope = unname(fit$coefficients[2L]), ss = sum(fit$residuals^2)
      )
    })
    first <- groups[[1L]]
    second <- groups[[2L]]
    n_1 <- first[["n"]]
    n_2 <- second[["n"]]
    reg_coef_1 <- first[["slope"]]
    reg_coef_2 <- second[["slope"]]
    error_variance <- (first[["ss"]] + second[["ss"]])/(n_1 + n_2 - 4)
    mean_Z <- mean(z)
    var_Z <- stats::var(z)
  } else {
    if (any(!vapply(
      list(outcome, treatment, covariate, group_order), is.null,
      TRUE
    ))) {
      .dmar_refuse_argument("Raw-data column names and group_order need data.",
        arg = "data"
      )
    }
    if (!all(vapply(list(
      estimate, error_variance, var_Z, n_1, n_2, reg_coef_1,
      reg_coef_2, mean_Z
    ), finite, TRUE))) {
      .dmar_refuse_argument(
        "Supply the estimate and finite sample summary statistics.",
        arg = "estimate"
      )
    }
  }
  if (var_Z <= 0) {
    .dmar_refuse_argument("The covariate variance must be positive.",
      arg = "var_Z"
    )
  }
  point <- switch(covariate_value,
    sample_mean = mean_Z,
    mean_plus_sd = mean_Z + sqrt(var_Z),
    mean_minus_sd = mean_Z - sqrt(var_Z),
    fixed = fixed_value,
    known_population_mean = fixed_value
  )
  if (!is.null(data)) {
    estimate <- (first[["mean_y"]] + reg_coef_1*(point - first[["mean_z"]])) -
      (second[["mean_y"]] + reg_coef_2*(point - second[["mean_z"]]))
  }
  type <- if (fixed) "fixed" else if (covariate_value == "sample_mean") {
    "sample_mean"
  } else {
    "sd"
  }
  known <- covariate_value == "known_population_mean"
  variance <- var_ete(error_variance, var_Z, n_1, n_2, reg_coef_1, reg_coef_2,
    if (known) point else mean_Z, point,
    type = if (known) "population" else "sample",
    covariate_value = type
  )$value
  if (!is.finite(variance) || variance <= 0) {
    .dmar_refuse(
      "The estimated random-covariate variance is not positive and finite.",
      "computation_failed"
    )
  }
  se <- sqrt(variance)
  df <- as.double(n_1) + n_2 - 4
  statistic <- estimate/se
  half <- stats::qt((1 - conf_level)/2, df, lower.tail = FALSE)*se
  out <- data.frame(
    term = c(
      "ci_lower", "treatment_effect", "ci_upper", "se", "t_value",
      "df", "p_value", "covariate_point", "n_1", "n_2"
    ),
    value = c(
      estimate - half, estimate, estimate + half, se, statistic,
      df, 2*stats::pt(-abs(statistic), df), point, n_1, n_2
    )
  )
  attr(out, "ci_method") <- "random_covariate_t"
  if (!is.null(group_order)) attr(out, "group_labels") <- group_order
  .as_dmar_tbl(out, conf_level = conf_level, p_terms = "p_value")
}
