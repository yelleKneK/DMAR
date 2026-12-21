# A block-diagonal covariance MLE retains both unrestricted within-pair
# covariance matrices. Its independence baseline retains only the variances.
.sem_inverse_pairs <- function(fit, opt) {
  pt <- lavaan::parTable(fit)
  free <- pt[pt$free > 0L, , drop = FALSE]
  pairs <- free[free$lhs != free$rhs, , drop = FALSE]
  vars <- as.vector(t(as.matrix(pairs[c("lhs", "rhs")])))
  fixed <- pt[pt$free == 0L, , drop = FALSE]
  if (!identical(opt$likelihood, "wishart") ||
        any(pt$op != "~~") || nrow(free) != 6L || nrow(pairs) != 2L ||
        length(unique(vars)) != 4L ||
        !setequal(vars, lavaan::lavNames(fit, "ov")) ||
        !setequal(free$lhs[free$lhs == free$rhs], vars) ||
        anyDuplicated(free$free) || any(fixed$est != 0) ||
        any(is.finite(free$lower)) || any(is.finite(free$upper)) ||
        lavaan::lavInspect(fit, "norig") != lavaan::lavInspect(fit, "ntotal")) {
    .dmar_refuse(c("The inverse CFI interval requires complete Wishart ML ",
                   "with four observed variables, four free variances and ",
                   "two free covariances linking disjoint pairs."),
                 "unsupported_model")
  }
  vars
}

# Covariances of the resampled rows are sufficient for every refit
# along the path. log(det(A' S_b A)) = log(det(S_b)) + 2 log(abs(det(A))).
.sem_inverse_resamples <- function(x, B) {
  n <- nrow(x)
  draws <- matrix(0, nrow = B, ncol = 16L)
  log_det <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    index <- sample.int(n, n, replace = TRUE)
    sample_cov <- stats::cov(x[index, , drop = FALSE])
    ch <- tryCatch(chol(sample_cov), error = function(e) NULL)
    if (!is.null(ch) && min(diag(ch)) > 1e-7*max(diag(ch))) {
      draws[b, ] <- sample_cov
      log_det[b] <- 2*sum(log(diag(ch)))
    }
  }
  list(moments = draws, log_det = log_det)
}

.sem_inverse_fit <- function(fit, vars, B, conf_level) {
  x <- scale(lavaan::lavInspect(fit, "data")[, vars, drop = FALSE])
  n <- nrow(x)
  R <- stats::cov(x)
  inv_root <- .bs_sym_sqrt(R, "sample correlation matrix", inverse = TRUE)
  M <- R
  M[1:2, 3:4] <- M[3:4, 1:2] <- 0
  block_log <- log1p(-R[1, 2]^2) + log1p(-R[3, 4]^2)
  canonical <- svd(.bs_sym_sqrt(M[1:2, 1:2], "first pair", inverse = TRUE) %*%
                     R[1:2, 3:4] %*%
                     .bs_sym_sqrt(M[3:4, 3:4], "second pair", inverse = TRUE),
                   nu = 0, nv = 0)$d
  if (canonical[1L] >= 1) {
    .dmar_refuse("The sample correlation matrix must be positive definite.",
                 "unsupported_model")
  }
  if (-block_log <= sqrt(.Machine$double.eps) ||
        canonical[1L] <= sqrt(.Machine$double.eps)) {
    .dmar_refuse(c("The standardized covariance path needs within-pair ",
                   "association and a nonzero between-pair discrepancy."),
                 "unsupported_model")
  }
  ratio <- canonical[2L]/canonical[1L]
  model_discrepancy <- function(t) -log1p(-t^2) - log1p(-(t*ratio)^2)
  population_cfi <- function(t) -block_log/(model_discrepancy(t) - block_log)
  discrepancy <- model_discrepancy(canonical[1L])
  baseline <- discrepancy - block_log
  if ((n - 1)*baseline <= 6) {
    .dmar_refuse("The adjusted baseline-model discrepancy must be positive.",
                 "unsupported_model")
  }
  observed <- ((n - 1)*discrepancy - 4)/((n - 1)*baseline - 6)
  estimate <- unname(lavaan::fitMeasures(fit, "cfi"))
  resamples <- .sem_inverse_resamples(x, B)
  tail <- (1 - conf_level)/2
  cache <- new.env(parent = emptyenv())
  evaluate <- function(t) {
    key <- sprintf("%.17g", t)
    if (exists(key, cache, inherits = FALSE)) return(cache[[key]])
    parent <- M + (t/canonical[1L])*(R - M)
    A <- inv_root %*% .bs_sym_sqrt(parent, "bootstrap population")
    # Refit the four variances and two covariances to each transformed draw.
    products <- cbind(
      as.vector(tcrossprod(A[, 1L])), as.vector(tcrossprod(A[, 2L])),
      as.vector(tcrossprod(A[, 3L])), as.vector(tcrossprod(A[, 4L])),
      as.vector(tcrossprod(A[, 1L], A[, 2L])),
      as.vector(tcrossprod(A[, 3L], A[, 4L]))
    )
    covs <- resamples$moments %*% products
    ok <- is.finite(resamples$log_det)
    values <- rep(NA_real_, B)
    v <- covs[ok, , drop = FALSE]
    log_base <- rowSums(log(v[, 1:4, drop = FALSE]))
    # Standardize the two refitted covariances by their resampled SDs.
    block1 <- log1p(-v[, 5L]^2/(v[, 1L]*v[, 2L]))
    block2 <- log1p(-v[, 6L]^2/(v[, 3L]*v[, 4L]))
    log_sat <- resamples$log_det[ok] + discrepancy - model_discrepancy(t)
    f0 <- log_base - log_sat
    denom <- (n - 1)*f0 - 6
    target <- (n - 1)*(f0 + block1 + block2) - 4
    values[ok] <- ifelse(denom > 0, target/denom, NA_real_)
    valid <- is.finite(values)
    bounds <- if (sum(valid) >= 2L) {
      stats::quantile(values[valid], c(tail, 1 - tail), names = FALSE, type = 5)
    } else {
      c(NA_real_, NA_real_)
    }
    result <- c(t = t, low = bounds[1L], high = bounds[2L], used = sum(valid))
    cache[[key]] <- result
    result
  }
  # Check for disconnected or reversed crossings before solving the two
  # equal-tail tests. The upper grid point is strictly positive definite.
  grid <- unique(sort(c(seq(0, 0.99, length.out = 51L), canonical[1L],
                        0.999, 0.9999, 1 - 1e-7)))
  curve <- t(vapply(grid, evaluate, numeric(4L)))
  endpoint <- function(tail_name) {
    difference <- curve[, tail_name] - observed
    if (any(!is.finite(difference))) return(NA_real_)
    above <- difference >= 0
    if (any(diff(above) < 0) || !any(above)) return(NA_real_)
    first <- which(above)[1L]
    if (first == 1L) return(0)
    f <- function(t) unname(evaluate(t)[tail_name]) - observed
    root <- stats::uniroot(f, grid[c(first - 1L, first)], tol = 1e-9)$root
    if (abs(f(root)) > 1e-5) return(NA_real_)
    root
  }
  roots <- c(endpoint("high"), endpoint("low"))
  empty <- isTRUE(curve[1L, "low"] > observed && all(curve[, "low"] > observed))
  diagnostics <- as.data.frame(do.call(rbind, as.list(cache)))
  diagnostics <- diagnostics[order(diagnostics$t), , drop = FALSE]
  diagnostics$singular <- sum(!is.finite(resamples$log_det))
  diagnostics$undefined <- B - diagnostics$used - diagnostics$singular
  rownames(diagnostics) <- NULL
  used <- min(diagnostics$used)
  verdict <- .dmar_boot_settle(
    B, used, tail = tail, conf_level = conf_level, fun = "sem_fit_bootstrap_ci",
    quantity = "the inverse CFI test",
    dropped_because = "had undefined fit at a tested population"
  )
  limits <- c(NA_real_, NA_real_)
  status <- if (empty) "empty" else "unresolved"
  if (!empty && verdict$formed && all(is.finite(roots)) &&
        roots[2L] >= roots[1L]) {
    limits <- rev(population_cfi(roots))
    status <- "interval"
  } else {
    msg <- paste("The inverse CFI confidence set is", status,
                 "on the standardized covariance path.")
    .dmar_warn(msg, "result_qualified")
  }
  result <- data.frame(term = "cfi", estimate = estimate, ci_lower = limits[1L],
                       ci_upper = limits[2L])
  attr(result, "bootstrap") <- list(
    B = B, B_used = used, n_dropped = B - used,
    attempted = B, returned = used, usable = used, failed = B - used,
    reasons = c(error = 0L, non_finite = B - used),
    B_required = verdict$B_required, bootstrap_status = verdict$status,
    singular_draws = which(!is.finite(resamples$log_det)),
    path = diagnostics, confidence_set = status
  )
  attr(result, "method") <- list(
    method = "inverse_cfi", pairs = matrix(vars, 2L),
    standardized_covariance = M, observed = observed
  )
  .as_dmar_tbl(result, conf_level = conf_level)
}
