#' Transformed Bootstrap Intervals for SEM Fit
#'
#' Forms percentile intervals for RMSEA and CFI from the Yuan, Hayashi,
#' and Yanagihara transformed-case bootstrap studied by Zhang and Savalei.
#' The data transformation imposes a bias-adjusted discrepancy before
#' resampling. Both indices are recomputed on each fitted bootstrap draw.
#' A second method inverts an equal-tail CFI test for two pairs of indicators.
#' The example requires the suggested package \pkg{lavaan}.
#' @param fit A regular, single-group continuous normal-theory ML
#'   covariance model fitted to complete independent raw observations.
#' @param B Number of attempted transformed bootstrap samples.
#' @param conf_level Pointwise interval confidence level, default 0.95.
#' @param seed Optional integer seed. The caller's RNG is restored.
#' @param method Use \code{"yhy"} for transformed percentiles or
#'   \code{"inverse_cfi"} for a model-specific inverted CFI test.
#' @details For \code{"inverse_cfi"}, supply a single-group Wishart ML
#'   covariance model with four observed variables, four free variances
#'   and two free covariances joining disjoint pairs. Cases must be
#'   complete and independent. The model-specific population CFI is one
#'   minus the ratio of the target to the independence-model ML
#'   discrepancy. Standardize the observations and construct covariance
#'   populations between and beyond the fitted and observed correlations,
#'   within the positive-definite domain. In each resample, refit the
#'   target and baseline by retaining its two within-pair covariance
#'   blocks or its variances, respectively. The signed ratio of their
#'   degrees-of-freedom-adjusted chi-square statistics is evaluated on
#'   both the original and resampled data. Its equal-tail quantiles
#'   (type 5) are inverted, and the endpoints are mapped to population
#'   CFI. This interval pertains to the specified pairs and baseline.
#'   A nonpositive adjusted baseline prevents estimation of the test
#'   statistic. The bootstrap attribute gives the usable counts at each
#'   evaluated population, the smallest usable count, and whether the
#'   interval formed. An empty or unresolved test inversion has missing
#'   limits. The point estimate is the usual sample CFI. For two pairs
#'   with within-pair correlations .5, N = 300 and between-pair
#'   correlations .06 or .18, 95% intervals covered in .930--.965 of all
#'   200 studies per design under normal or centered lognormal innovations.
#'   At the exact-fit boundary, five normal and one lognormal study in
#'   200 gave an empty confidence set.
#'
#'   For \code{"yhy"}, the transformed distribution is that implemented by
#'   \code{lavaan::bootstrapLavaan(type = "yuan")}. Extreme nonnormality,
#'   near-exact fit and inadmissible estimates affect coverage. Each reported
#'   interval conditions on draws with a proper fit and both indices finite.
#'   In a four-variable, two-block simulation at N = 300 with 150 samples
#'   per design, nominal 95% coverage for RMSEA .122 was .933 for normal
#'   data and .900 for skewed data. Corresponding CFI coverage at .907
#'   was .940 and .920. See the study design before generalizing these rates.
#' @return A table with RMSEA and CFI for YHY, or CFI alone for the
#'   inverse test, with the requested interval endpoints. The
#'   \code{bootstrap} attribute counts attempted and returned draws.
#' @references Zhang, X., & Savalei, V. (2016). Bootstrapping confidence
#'   intervals for fit indexes in structural equation modeling.
#'   \emph{Structural Equation Modeling, 23}, 392--408.
#'   \doi{10.1080/10705511.2015.1118692}
#'   Cheng, C., & Wu, H. (2017). Confidence intervals of fit indexes by
#'   inverting a bootstrap test. \emph{Structural Equation Modeling, 24},
#'   870--880. \doi{10.1080/10705511.2017.1333432}
#' @seealso \code{\link{sem_fit_measures}}
#' @examples
#' # Covariances between the two pairs of indicators are restricted to zero.
#' fit <- lavaan::sem("x1 ~~ x2; x4 ~~ x5", lavaan::HolzingerSwineford1939)
#' sem_fit_bootstrap_ci(fit, B = 100, conf_level = 0.80, seed = 23)
#' @export
sem_fit_bootstrap_ci <- function(fit, B = 1000L, conf_level = 0.95,
                                 seed = NULL,
                                 method = c("yhy", "inverse_cfi")) {
  if (!missing(method)) .dmar_check_method(method, "method")
  method <- match.arg(method)
  opt <- .sem_fit_check(fit)
  .sem_probability(conf_level, "conf_level")
  tail <- (1 - conf_level)/2
  B <- .dmar_check_B(B, tail = tail, conf_level = conf_level)
  .dmar_local_seed(seed)
  if (!identical(fit@Data@data.type, "full") ||
        lavaan::lavInspect(fit, "ngroups") != 1L ||
        lavaan::lavInspect(fit, "nlevels") != 1L ||
        opt$estimator != "ML" || opt$se != "standard" ||
        opt$test[1L] != "standard" || isTRUE(opt$meanstructure) ||
        opt$missing != "listwise" || isTRUE(opt[[".sampling.weights"]]) ||
        length(lavaan::lavNames(fit, "ov.ord")) ||
        length(lavaan::lavNames(fit, "ov.x"))) {
    .dmar_refuse(c("Use a single-group complete continuous ML covariance ",
                   "model fitted to raw independent cases."),
                 "unsupported_model")
  }
  if (method == "inverse_cfi") {
    return(.sem_inverse_fit(fit, .sem_inverse_pairs(fit, opt), B, conf_level))
  }
  if (lavaan::fitMeasures(fit, "df") <= 0) {
    .dmar_refuse("The transformed bootstrap requires positive model df.",
                 "unsupported_model")
  }
  measures <- c("rmsea", "cfi")
  statistic <- function(f) {
    if (!.sem_admissible(f)) return(rep(NA_real_, 2L))
    unname(lavaan::fitMeasures(f, measures))
  }
  # Public formals changed from R/FUN to r/fun with lavaan 0.7.
  args <- list(object = fit, type = "yuan")
  modern <- "r" %in% names(formals(lavaan::bootstrapLavaan))
  args[[if (modern) "r" else "R"]] <- B
  args[[if (modern) "fun" else "FUN"]] <- statistic
  draws <- do.call(lavaan::bootstrapLavaan, args)
  keep <- stats::complete.cases(draws) & rowSums(!is.finite(draws)) == 0
  dropped <- attr(draws, "nonadmissible", exact = TRUE)
  if (length(dropped)) keep[dropped] <- FALSE
  usable <- sum(keep)
  verdict <- .dmar_boot_settle(
    B, usable, tail = tail, conf_level = conf_level,
    fun = "sem_fit_bootstrap_ci", quantity = "the pair of YHY fit indices",
    dropped_because = "did not provide both finite indices from a proper fit"
  )
  limits <- matrix(NA_real_, 2L, 2L)
  if (verdict$formed) {
    limits <- apply(draws[keep, , drop = FALSE], 2L, stats::quantile,
                    probs = c(tail, 1 - tail), names = FALSE)
  }
  out <- data.frame(term = measures, estimate = statistic(fit),
                    ci_lower = limits[1L, ], ci_upper = limits[2L, ])
  attr(out, "analysis_note") <- paste(
    "YHY interval coverage depends on distribution and misfit.",
    "In the tested skewed N = 300 design, nominal 95% RMSEA coverage was .90."
  )
  attr(out, "bootstrap") <- list(
    B = B, B_used = usable, n_dropped = B - usable,
    B_required = verdict$B_required,
    attempted = B, returned = usable, usable = usable, failed = B - usable,
    reasons = c(error = B - usable, non_finite = 0L),
    bootstrap_status = verdict$status, required = verdict$B_required,
    failed_draws = which(!keep)
  )
  .as_dmar_tbl(out, conf_level = conf_level)
}
