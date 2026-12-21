#' Modified Comparative Fit Index Across Measurement Invariance Models
#'
#' Compare an ordinary multigroup CFA invariance sequence with the
#' positively keyed, correlated baseline model of Lai and Yoon (2015).
#' @param data Data frame of independent cases with numeric continuous items.
#' @param factors Named list of disjoint indicator names, one or more factors
#'   with at least three indicators each. Key the indicators so loadings within
#'   each factor point in the same direction.
#' @param group Name of the grouping column. At least two observed groups are
#'   required. The models share all cases complete on the group and indicators.
#' @details The baseline holds means and variances equal across groups. All
#'   within-factor indicator correlations equal rho, and all between-factor
#'   indicator correlations equal rho times the common factor correlation phi.
#'   There are 2p + 2 parameters for p indicators and multiple factors,
#'   or 2p + 1 for one factor.
#'   The configural, metric, scalar and strict models use ordinary normal ML.
#'   Write e = chi-square minus df, d = e(current) minus e(previous),
#'   and b = e(baseline). Page 242 prints different denominator references
#'   for Studies 1 and 2. Both stepwise indices equal one minus max(d, 0)
#'   divided by max(b minus the reference e, d, 0). The previous-model
#'   reference reproduces the printed metric equation. The current-model
#'   reference reproduces the printed scalar equation. The authors do not
#'   print a separate strict equation. Both conventions are identified at
#'   each transition. The configural model has no preceding model. A zero
#'   denominator gives an unavailable result. A fitted baseline on the
#'   boundary does not supply a regular chi-square reference. Changes in CFI
#'   are descriptive comparisons, and this function sets no decision cutoff.
#' @return A table with one row per invariance model, its chi-square, df,
#'   conventional CFI and its change, and stepwise modified indices under the
#'   previous and current references. The \code{group_chisq} attribute gives the
#'   groups' contributions to each model's total normal-ML chi-square.
#'   The baseline attribute records its chi-square, df, rho, phi, fitted means
#'   and covariance. Group sizes and the original row numbers are retained.
#' @references Lai, M. H. C., & Yoon, M. (2015). A modified comparative fit
#'   index for factorial invariance studies. \emph{Structural Equation
#'   Modeling},
#'   22(2), 236--248. \doi{10.1080/10705511.2014.935928}
#' @examples
#' d <- lavaan::HolzingerSwineford1939
#' invariance_cfi(d, list(visual = paste0("x", 1:3), text = paste0("x", 4:6)),
#'   group = "school"
#' )
#' @export
invariance_cfi <- function(data, factors, group) {
  .compare_loading_inputs(data, factors, min_factors = 1L)
  items <- unlist(factors, use.names = FALSE)
  if (!is.character(group) || length(group) != 1L || is.na(group) ||
        !group %in% names(data) || group %in% items) {
    .dmar_refuse_argument(
      "Supply a grouping column distinct from every indicator.",
      arg = "group"
    )
  }
  rows <- which(stats::complete.cases(data[c(items, group)]))
  d <- data[rows, c(items, group), drop = FALSE]
  labels <- droplevels(as.factor(d[[group]]))
  n <- table(labels)
  p <- length(items)
  if (length(n) < 2L || any(n <= p)) {
    .dmar_refuse_argument(
      "Each group needs more complete cases than indicators.",
      arg = "group"
    )
  }
  baseline <- .invariance_common_baseline(
    as.matrix(d[items]), labels,
    lengths(factors)
  )
  ladder_levels <- c("configural", "metric", "scalar", "strict")
  ladder <- measurement_invariance(d,
    model = factors, group = group, levels = ladder_levels,
    missing = "listwise", estimator = "ML"
  )
  fits <- attr(ladder, "fits")
  metrics <- t(vapply(fits[ladder_levels], function(fit) {
    lavaan::fitMeasures(fit, c("chisq", "df", "cfi"))
  }, numeric(3L)))
  ncp <- metrics[, "chisq"] - metrics[, "df"]
  step <- c(NA_real_, diff(ncp))
  previous <- c(NA_real_, utils::head(ncp, -1L))
  step_index <- function(reference) {
    denom <- pmax(baseline$chisq - baseline$df - reference, step, 0)
    value <- rep(NA_real_, length(denom))
    ok <- is.finite(denom) & denom > 0 & !baseline$boundary
    value[ok] <- 1 - pmax(step[ok], 0)/denom[ok]
    value
  }
  out <- data.frame(
    model = ladder_levels, chisq = metrics[, "chisq"],
    df = metrics[, "df"], cfi = metrics[, "cfi"],
    cfi_change = c(NA_real_, diff(metrics[, "cfi"])),
    modified_cfi_previous = step_index(previous),
    modified_cfi_current = step_index(ncp), row.names = NULL
  )
  if (anyNA(out$modified_cfi_previous[-1L]) || anyNA(out$modified_cfi_current[
    -1L
  ])) {
    .dmar_warn(
      base::c(
        "A zero denominator or boundary optimum makes a modified CFI ",
        "unavailable."
      ), "result_qualified"
    )
  }
  attr(out, "group_chisq") <- do.call(rbind, lapply(
    ladder_levels,
    function(level) {
      fit <- fits[[level]]
      data.frame(
        model = level, group = lavaan::lavInspect(fit, "group.label"),
        chisq = unname(lavaan::lavInspect(fit, "test")$standard$stat.group)
      )
    }
  ))
  attr(out, "baseline") <- baseline
  attr(out, "group_sizes") <- n
  attr(out, "rows_used") <- rows
  .as_dmar_tbl(out)
}

.invariance_common_baseline <- function(Y, groups, sizes) {
  p <- ncol(Y)
  k <- length(sizes)
  ids <- split(seq_len(nrow(Y)), groups)
  n <- lengths(ids)
  N <- sum(n)
  means <- colMeans(Y)
  centered <- sweep(Y, 2L, means)
  sd <- sqrt(colMeans(centered^2))
  if (any(!is.finite(sd) | sd <= 0)) {
    .dmar_refuse_argument("Each indicator must vary on the common sample.",
      arg = "data"
    )
  }
  X <- sweep(centered, 2L, sd, "/")
  S <- crossprod(X)/N
  logs <- vapply(ids, function(rows) {
    z <- X[rows, , drop = FALSE]
    base <- tryCatch(chol(crossprod(sweep(z, 2L, colMeans(z)))/nrow(z)),
      error = function(e) NULL
    )
    if (is.null(base)) .dmar_refuse_argument(
      "Each group requires a positive-definite sample covariance.",
      arg = "data"
    )
    2*sum(log(diag(base)))
  }, numeric(1L))
  block <- rep(seq_len(k), sizes)
  within <- outer(block, block, "==")
  covariance <- function(par) {
    rho <- par[p + 1L]
    phi <- if (k > 1L) par[p + 2L] else NA_real_
    R <- matrix(rho, p, p)
    if (k > 1L) R[!within] <- rho*phi
    diag(R) <- 1
    R*tcrossprod(exp(par[seq_len(p)]))
  }
  objective <- function(par) {
    V <- covariance(par)
    ch <- tryCatch(chol(V), error = function(e) NULL)
    if (is.null(ch) || any(!is.finite(ch))) {
      return(1e100)
    }
    2*sum(log(diag(ch))) + sum(chol2inv(ch)*S)
  }
  low_phi <- if (k > 1L) -1/(k - 1)
  high_phi <- if (k > 1L) 1
  initial_phi <- if (k > 1L) 0.1
  fits <- lapply(c(0.15, 0.55), function(rho) {
    stats::optim(c(rep(0, p), rho, initial_phi),
      objective,
      method = "L-BFGS-B", lower = c(rep(-Inf, p), 0, low_phi),
      upper = c(rep(Inf, p), 1 - 1e-9, high_phi),
      control = list(factr = 1e5, ndeps = rep(1e-5, p + 1L + length(
        initial_phi
      )))
    )
  })
  good <- vapply(
    fits, function(f) f$convergence == 0L && is.finite(f$value),
    logical(1L)
  )
  if (!any(good)) .dmar_refuse(
    "The common-correlation baseline did not converge.", "model_fit_failed"
  )
  fits <- fits[good]
  best <- fits[[which.min(vapply(fits, function(f) f$value, numeric(1L)))]]
  par <- best$par
  rho <- par[p + 1L]
  phi <- if (k > 1L) par[p + 2L] else NA_real_
  list(
    chisq = max(0, N*(best$value - p) - sum(n*logs)),
    df = length(n)*(p + p*(p + 1)/2) - (2*p + 1L + (k > 1L)), rho = rho,
    phi = phi,
    means = means, covariance = covariance(par)*tcrossprod(sd),
    boundary = rho < 1e-7 || rho > 1 - 1e-7 ||
      (k > 1L && (phi < low_phi + 1e-7 || phi > 1 - 1e-7))
  )
}
