#' Average and Instantaneous Rates for Fitted Change Trajectories
#'
#' Summarize how quickly a fitted trajectory changes over an interval or
#' at a specified instant. An interval rate is the difference in fitted
#' outcome between endpoints divided by elapsed time. It also equals the
#' time average of the derivative on that interval for a smooth trajectory.
#' A straight-line slope on the observation occasions can estimate a
#' different quantity when the curve bends.
#'
#' @param fit A result from \code{\link{analysis_of_change}}.
#' @param start Numeric initial time, or times at which to evaluate
#'   instantaneous change if \code{end} is omitted.
#' @param end Optional finite endpoints. Supply one per starting time.
#'   Each endpoint must be strictly later than its corresponding start.
#' @param level Which trajectory to evaluate. \code{"unit"} reports fitted
#'   individual curves. \code{"mean_units"} averages their rates with
#'   equal weight per fitted unit. \code{"fixed"} uses the fixed effects
#'   (mean coefficients for two-stage fits). Averaging coefficients and
#'   averaging rates can give different answers for nonlinear models.
#' @details The returned rates are fitted-curve summaries in outcome units
#'   per time unit. The original measurement scale and time origin apply.
#'   For mixed-effects fits, individual coefficients are conditional
#'   predictions. For older saved fits without retained identifiers, the
#'   reported unit numbers index the rows of the retained coefficient matrix.
#' @return A table of starting and ending times, kind and level of rate,
#'   unit identifier where applicable, and estimated rate of change.
#' @references
#' Kelley, K. (2003). \emph{Delineating the average rate of change and
#' consequences of fitting an incorrect growth model}. Master's thesis,
#' University of Notre Dame.
#'
#' Kelley, K., & Maxwell, S. E. (2008). Delineating the average rate of
#' change in longitudinal models. \emph{Journal of Educational and
#' Behavioral Statistics, 33}, 307--332. \doi{10.3102/1076998607306074}
#'
#' Kelley, K., & Maxwell, S. E. (2009). The average rate of change for
#' continuous time models. \emph{Behavior Research Methods, 41},
#' 268--278. \doi{10.3758/BRM.41.2.268}
#' @seealso \code{\link{analysis_of_change}}
#' @examples
#' dat <- expand.grid(id = 1:3, time = 0:4)
#' dat$y <- with(dat, id + time + id*time^2 + 0.01*sin(time))
#' fit <- analysis_of_change(dat,
#'   id = "id", time = "time", outcome = "y",
#'   model = "polynomial", order = 2L
#' )
#' average_rate_of_change(fit, start = 1, end = 3)
#' @export
average_rate_of_change <- function(fit, start, end = NULL,
                                   level = c("unit", "mean_units", "fixed")) {
  if (!missing(level)) .dmar_check_method(level, "level")
  level <- match.arg(level)
  model <- attr(fit, "model", exact = TRUE)
  units <- attr(fit, "per_unit_estimates", exact = TRUE)
  if (!is.data.frame(fit) || length(model) != 1L ||
        !model %in% c("polynomial", names(.growth_curves)) ||
        !all(c("term", "estimate") %in% names(fit)) || !is.matrix(units) ||
        !nrow(units) || !identical(as.character(fit$term), colnames(units))) {
    .dmar_refuse_argument("Supply an intact analysis_of_change() result.",
      arg = "fit"
    )
  }
  finite_times <- function(x) {
    is.numeric(x) && is.null(dim(x)) && length(x) && all(is.finite(x))
  }
  if (!finite_times(start)) {
    .dmar_refuse_argument("Supply finite starting times.", arg = "start")
  }
  average <- !is.null(end)
  if (average && (!finite_times(end) || length(end) != length(start) ||
                    any(end <= start))) {
    .dmar_refuse_argument("Each start needs one finite, strictly later end.",
      arg = c("start", "end")
    )
  }
  if (level == "fixed") {
    units <- matrix(fit$estimate,
      nrow = 1L,
      dimnames = list("fixed", as.character(fit$term))
    )
  }
  ids <- rownames(units)
  if (is.null(ids)) ids <- as.character(seq_len(nrow(units)))
  value <- function(p, t, derivative) {
    if (model == "polynomial") {
      powers <- seq_along(p) - 1L
      if (derivative) {
        p <- (powers*p)[-1L]
        powers <- powers[-1L] - 1L
      }
      return(drop(outer(t, powers, "^") %*% p))
    }
    curve <- .growth_curves[[model]]
    if (!derivative) return(curve$mean(t, p))
    if (model == "negative_exponential") {
      return(-p[["gamma"]]*p[["zeta"]]*exp(-p[["gamma"]]*t))
    }
    # These curves depend on time and location through t - beta.
    -curve$grad(t, p)[, "beta"]
  }
  rates <- matrix(NA_real_, nrow = length(start), ncol = nrow(units))
  for (i in seq_len(nrow(units))) {
    p <- units[i, ]
    rates[, i] <- if (average) {
      (value(p, end, FALSE) - value(p, start, FALSE))/(end - start)
    } else {
      value(p, start, TRUE)
    }
  }
  if (any(!is.finite(rates))) {
    .dmar_refuse_argument("The fitted rate is nonfinite at a requested time.",
      arg = c("fit", "start", "end")
    )
  }
  if (level == "mean_units") rates <- matrix(rowMeans(rates), ncol = 1L)
  result <- data.frame(
    start = rep(start, ncol(rates)),
    end = if (average) rep(end, ncol(rates)) else NA_real_,
    kind = if (average) "average" else "instantaneous", level = level,
    unit = if (level == "unit") rep(ids, each = length(
      start
    )) else NA_character_,
    estimate = as.vector(rates)
  )
  .as_dmar_tbl(result)
}
