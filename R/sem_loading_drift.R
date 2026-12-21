#' Compare Measurement Loadings Before and After Adding Structural Paths
#'
#' Fits a correlated-factor measurement model and a simultaneous structural
#' equation model. Both models use the same indicators and cases. Reports
#' the simultaneous minus measurement-only fully standardized loading for
#' each indicator, oriented toward the first item in its factor.
#'
#' @param data Data frame of independent cases and continuous variables.
#' @param factors Named list of disjoint indicator sets as in
#'   \code{\link{fa_compare_loadings}}.
#' @param structural Model string containing structural regressions and
#'   covariances among the factors and any distinct observed variables.
#'   At least one regression is required. All structural observations are
#'   analyzed as random variables. Measurement equations come from
#'   \code{factors}.
#' @param ci_method Use \code{"none"} for point estimates or
#'   \code{"percentile"} for paired case-bootstrap intervals for
#'   simultaneous minus measurement-only loadings.
#' @inheritParams fa_compare_loadings
#' @details Each model uses normal-theory ML on cases complete across all
#'   selected indicators and observed structural variables. The correlated
#'   measurement-only model omits the observed structural variables. Each
#'   bootstrap draw refits both models on the same sampled rows. Intervals
#'   are pointwise percentiles among draws with two admissible solutions.
#'   A difference describes sensitivity to the added structural model.
#'   It cannot identify a particular incorrect path or measurement item.
#' @return A list with the per-item \code{loadings}, observed \code{fits},
#'   common original \code{rows_used}, and \code{bootstrap} attempt,
#'   usable and failed counts, including the failure reason for each draw.
#' @references Burt, R. S. (1976). Interpretational confounding of unobserved
#'   variables in structural equation models. \emph{Sociological Methods &
#'   Research, 5}, 3--52. \doi{10.1177/004912417600500101}
#' @examples
#' f <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6))
#' sem_loading_drift(lavaan::HolzingerSwineford1939, f, "ageyr ~ visual")
#' @export
sem_loading_drift <- function(data, factors, structural,
                              ci_method = c("none", "percentile"), B = 1000L,
                              conf_level = 0.95, seed = NULL, progress = NULL) {
  .fa_require_lavaan()
  input <- .compare_loading_inputs(data, factors)
  if (!is.character(structural) || length(structural) != 1L ||
        is.na(structural) || !nzchar(structural)) {
    .dmar_refuse_argument("Supply structural paths as one model string.",
                          arg = "structural")
  }
  pt <- lavaan::lavParseModelString(structural, as.data.frame. = TRUE)
  nodes <- unique(c(pt$lhs, pt$rhs))
  if (any(!pt$op %in% c("~", "~~")) || !any(pt$op == "~") ||
        any(nodes %in% input$items) || any(pt$block != 1L) ||
        length(attr(pt, "constraints"))) {
    .dmar_refuse_argument(
      c("Specify structural regressions and covariances between factors ",
        "and separate observed variables, without additional constraints."),
      arg = "structural"
    )
  }
  external <- setdiff(nodes, names(factors))
  if (length(setdiff(external, names(data)))) {
    .dmar_refuse_argument("A named structural variable is absent from data.",
                          arg = "structural")
  }
  variables <- c(input$items, external)
  values <- .fa_data(data, variables)
  rows <- which(stats::complete.cases(values))
  used <- values[rows, , drop = FALSE]
  if (nrow(used) <= ncol(used)) {
    .dmar_refuse_argument("Common complete cases must outnumber the variables.",
                          arg = "data")
  }
  if (!missing(ci_method)) .dmar_check_method(ci_method, "ci_method")
  ci_method <- match.arg(ci_method)
  .dmar_check_conf_level(conf_level)
  tail <- (1 - conf_level)/2
  if (ci_method == "percentile") {
    B <- .dmar_check_B(B, tail = tail, conf_level = conf_level)
  }
  .dmar_local_seed(seed)
  progress <- .check_progress(progress)
  mm <- paste(vapply(names(factors), function(k) {
    paste(k, "=~", paste(factors[[k]], collapse = " + "))
  }, character(1)), collapse = "\n")
  models <- c(measurement = mm,
              simultaneous = paste(mm, structural, sep = "\n"))
  pair <- function(d, observed) {
    check <- .compare_loading_covariance(d)
    if (check$status != "ok") return(list(failure = check$status))
    fits <- entries <- vector("list", 2L)
    names(fits) <- names(models)
    for (i in seq_along(models)) {
      f <- suppressWarnings(.lavaan_no_correlation_note(lavaan::sem(
        models[[i]], data = d, std.lv = TRUE, fixed.x = FALSE, estimator = "ML",
        se = "none", test = if (observed) "standard" else "none",
        baseline = FALSE, meanstructure = FALSE
      )))
      if (!isTRUE(lavaan::lavInspect(f, "converged"))) {
        return(list(failure = paste(names(models)[i], "not converged")))
      }
      if (!isTRUE(suppressWarnings(.sem_admissible(f)))) {
        return(list(failure = paste(names(models)[i], "inadmissible")))
      }
      entry <- .compare_loading_extract(f, factors)
      if (entry$status != "ok") {
        return(list(failure = paste(names(models)[i], entry$status,
                                    entry$detail)))
      }
      entries[[i]] <- entry$loadings
      if (observed) fits[[i]] <- f
    }
    list(fits = fits, measurement = entries[[1L]], simultaneous = entries[[2L]],
         difference = entries[[2L]] - entries[[1L]])
  }
  reference <- tryCatch(pair(used, TRUE), error = function(e) {
    list(failure = conditionMessage(e))
  })
  if (!is.null(reference$failure)) {
    .dmar_refuse(c("An observed fit failed: ", reference$failure),
                 "measurement_fit_failed")
  }
  loadings <- data.frame(
    factor = rep(names(factors), lengths(factors)), item = input$items,
    measurement = reference$measurement, simultaneous = reference$simultaneous,
    difference = reference$difference, ci_lower = NA_real_, ci_upper = NA_real_
  )
  attempts <- if (ci_method == "percentile") B else 0L
  failures <- rep(NA_character_, attempts)
  draws <- matrix(NA_real_, attempts, nrow(loadings))
  for (b in seq_len(attempts)) {
    index <- sample.int(nrow(used), replace = TRUE)
    x <- tryCatch(pair(used[index, , drop = FALSE], FALSE),
                  error = function(e) list(failure = conditionMessage(e)))
    if (is.null(x$failure)) draws[b, ] <- x$difference else
      failures[b] <- x$failure
    .boot_progress(progress, b, attempts)
  }
  usable <- sum(is.na(failures))
  verdict <- NULL
  if (attempts) {
    verdict <- .dmar_boot_settle(
      attempts, usable, tail = tail, conf_level = conf_level,
      fun = "sem_loading_drift", quantity = "the loading difference",
      dropped_because = "did not yield two admissible fits"
    )
    if (verdict$formed) {
      lim <- apply(draws[is.na(failures), , drop = FALSE], 2L, stats::quantile,
                   probs = c(tail, 1 - tail), names = FALSE)
      loadings$ci_lower <- lim[1L, ]
      loadings$ci_upper <- lim[2L, ]
    }
  }
  bad <- which(!is.na(failures))
  list(loadings = loadings, fits = reference$fits, rows_used = rows,
       bootstrap = list(attempted = attempts, usable = usable,
                        dropped = length(bad), verdict = verdict,
                        failures = data.frame(attempt = bad,
                                              reason = failures[bad])),
       conf_level = conf_level, ci_method = ci_method)
}
