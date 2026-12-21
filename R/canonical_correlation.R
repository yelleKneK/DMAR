#' Canonical Correlations and Multivariate Set Association
#'
#' Estimate correlations between successively chosen standardized linear
#' combinations of two variable sets. Cohen's set R-squared summarizes how
#' much of the generalized variance of one set the other explains.
#' @param data Numeric matrix or data frame with one independent observation
#'   per row. All calculations use the same rows complete on the variables
#'   in either set and any covariates. Other columns are ignored.
#' @param x,y Nonempty character vectors naming the two disjoint variable sets.
#' @param covariates Optional names of variables to remove by linear regression.
#' @param adjust Remove covariates from \code{"both"} sets for a partial
#'   association (default), or from only \code{"x"} or \code{"y"} for a
#'   semipartial association. One-sided adjustment requires covariates.
#' @param S Alternatively a named sample covariance or correlation matrix
#'   computed on one common sample. Covariances use divisor N minus one.
#' @param N Sample size represented by S. It must exceed the number of
#'   selected variables including covariates.
#' @details The first canonical correlation is the largest correlation of
#'   a linear combination of x with a linear combination of y. Later pairs
#'   maximize the correlation subject to orthogonality to preceding scores
#'   within each set. Weights apply to the standardized variables after any
#'   requested adjustment. For each pair, its largest absolute x loading
#'   is oriented positively. Tied roots identify a subspace whose individual
#'   directions are arbitrary. Each directional redundancy is the mean squared
#'   structure loading in the receiving set times the squared canonical
#'   correlation. Summing over roots gives the mean variance in that set
#'   explained by the other set.
#'
#'   Cohen's set R-squared is one minus the product over roots of one minus
#'   the squared correlation. It reduces to ordinary multiple R-squared
#'   when one set contains a single variable. It differs from the average
#'   fraction of marginal variance explained. Sample correlations are
#'   selected for maximal association and can be optimistic with small N.
#'
#'   Each approximate Bartlett chi-square test concerns its root and all
#'   smaller population roots jointly. The test assumes independent
#'   multivariate-normal cases and an interior, nonsingular population
#'   covariance. Common covariates reduce the residual degrees of freedom.
#'   One-sided adjustment receives descriptive estimates only. At a
#'   numerically perfect root the reference distribution is unavailable.
#'   The fitted table gives tests of the remaining roots together.
#' @return \code{canonical_correlation()} returns one row per canonical
#'   dimension with its correlation, squared correlation, directional
#'   redundancies, remaining Wilks lambda and approximate test. Its
#'   \code{weights} and \code{loadings} attributes give one matrix per set.
#'   \code{set_correlation()} returns the overall set R-squared, Wilks
#'   lambda, directional total redundancies, overall test and N. Both
#'   retain selected variables, adjustment and original complete row indices.
#' @references Hotelling, H. (1936). Relations between two sets of variates.
#'   \emph{Biometrika, 28}, 321--377. \doi{10.1093/biomet/28.3-4.321}
#'
#'   Bartlett, M. S. (1941). The statistical significance of canonical
#'   correlations. \emph{Biometrika, 32}, 29--37. \doi{10.1093/biomet/32.1.29}
#'
#'   Cohen, J. (1982). Set correlation as a general multivariate data-analytic
#'   method. \emph{Multivariate Behavioral Research, 17}, 301--341.
#'   \doi{10.1207/s15327906mbr1703_2}
#' @examples
#' canonical_correlation(mtcars, c("mpg", "disp"), c("wt", "hp"))
#' set_correlation(mtcars, c("mpg", "disp"), c("wt", "hp"), covariates = "am")
#' @export
canonical_correlation <- function(data = NULL, x, y, covariates = NULL,
                                  adjust = c("both", "x", "y"), S = NULL,
                                  N = NULL) {
  if (!missing(adjust)) .dmar_check_method(adjust, "adjust")
  adjust <- match.arg(adjust)
  fit <- .canonical_fit(data, x, y, covariates, adjust, S, N)
  out <- fit$table
  attr(out, "weights") <- fit$weights
  attr(out, "loadings") <- fit$loadings
  attr(out, "variables") <- list(
    x = x, y = y, covariates = covariates,
    adjust = adjust
  )
  attr(out, "rows_used") <- fit$rows_used
  .as_dmar_tbl(out)
}

#' @rdname canonical_correlation
#' @export
set_correlation <- function(data = NULL, x, y, covariates = NULL,
                            adjust = c("both", "x", "y"), S = NULL, N = NULL) {
  if (!missing(adjust)) .dmar_check_method(adjust, "adjust")
  adjust <- match.arg(adjust)
  fit <- .canonical_fit(data, x, y, covariates, adjust, S, N)
  table <- fit$table
  out <- data.frame(
    set_R2 = -expm1(fit$log_lambda[1L]),
    wilks_lambda = table$wilks_lambda[1L],
    redundancy_x_given_y = sum(table$redundancy_x_given_y),
    redundancy_y_given_x = sum(table$redundancy_y_given_x),
    chi_square = table$chi_square[1L], df = table$df[1L],
    p_value = table$p_value[1L], test_status = table$test_status[1L],
    N = table$N[1L]
  )
  attr(out, "variables") <- list(
    x = x, y = y, covariates = covariates,
    adjust = adjust
  )
  attr(out, "rows_used") <- fit$rows_used
  .as_dmar_tbl(out)
}

.canonical_fit <- function(data, x, y, covariates, adjust, S, N) {
  if (!is.character(x) || !length(x) || !is.character(y) || !length(y) ||
        !(is.null(covariates) || is.character(covariates))) {
    .dmar_refuse_argument("Supply nonempty variable names for both sets.",
      arg = c("x", "y")
    )
  }
  sets <- c(x, y)
  keep <- c(sets, covariates)
  if (anyNA(keep) || any(!nzchar(keep)) || anyDuplicated(keep)) {
    .dmar_refuse_argument(
      "Use distinct names across both sets and all covariates.",
      arg = c("x", "y", "covariates")
    )
  }
  if (adjust != "both" && !length(covariates)) {
    .dmar_refuse_argument("One-sided adjustment requires covariates.",
      arg = "covariates"
    )
  }
  input <- .canonical_input(data, S, N, keep)
  R <- input$correlation
  N <- input$N
  if (N <= length(keep)) {
    .dmar_refuse_argument(
      "N must exceed the total number of selected variables.",
      arg = "N"
    )
  }
  Rsets <- R[sets, sets, drop = FALSE]
  if (length(covariates)) {
    cc <- .canonical_chol(R[covariates, covariates, drop = FALSE])
    proj <- forwardsolve(t(cc), R[covariates, sets, drop = FALSE])
    shared <- crossprod(proj)
    dimnames(shared) <- list(sets, sets)
    if (adjust == "x") shared[y, y] <- 0
    if (adjust == "y") shared[x, x] <- 0
    Rsets <- Rsets - shared
    if (any(diag(Rsets) <= 64*.Machine$double.eps)) {
      .dmar_refuse_argument(
        "A selected variable has no resolved variation after adjustment.",
        arg = "covariates"
      )
    }
    Rsets <- stats::cov2cor(Rsets)
  }
  xx <- Rsets[x, x, drop = FALSE]
  yy <- Rsets[y, y, drop = FALSE]
  xc <- .canonical_chol(xx)
  yc <- .canonical_chol(yy)
  xy <- forwardsolve(t(xc), Rsets[x, y, drop = FALSE])
  sv <- svd(t(forwardsolve(t(yc), t(xy))))
  r <- pmin(sv$d, 1)
  ax <- backsolve(xc, sv$u)
  ay <- backsolve(yc, sv$v)
  load_x <- xx %*% ax
  direction <- apply(load_x, 2L, function(z) sign(z[which.max(abs(z))]))
  ax <- sweep(ax, 2L, direction, "*")
  ay <- sweep(ay, 2L, direction, "*")
  rownames(ax) <- x
  rownames(ay) <- y
  colnames(ax) <- colnames(ay) <- paste0("root", seq_along(r))
  load_x <- xx %*% ax
  load_y <- yy %*% ay
  index <- seq_along(r)
  log_lambda <- rev(cumsum(rev(log1p(-r^2))))
  df <- (length(x) - index + 1L)*(length(y) - index + 1L)
  multiplier <- N - 1 - length(covariates) - (length(sets) + 1)/2
  chi_square <- -multiplier*log_lambda
  test_status <- "approximate"
  if (adjust != "both") test_status <- "descriptive_semipartial"
  if (any(r >= 1 - 64*.Machine$double.eps)) test_status <- "perfect_root"
  if (test_status != "approximate") {
    chi_square[] <- NA_real_
    df[] <- NA_integer_
  }
  table <- data.frame(
    root = index, correlation = r, squared_correlation = r^2,
    redundancy_x_given_y = unname(colMeans(load_x^2))*r^2,
    redundancy_y_given_x = unname(colMeans(load_y^2))*r^2,
    wilks_lambda = exp(log_lambda), chi_square = chi_square, df = df,
    p_value = stats::pchisq(chi_square, df, lower.tail = FALSE),
    test_status = test_status, N = N
  )
  list(
    table = table, weights = list(x = ax, y = ay),
    loadings = list(x = load_x, y = load_y), log_lambda = log_lambda,
    rows_used = input$rows
  )
}

.canonical_chol <- function(S) {
  if (rcond(S) <= 64*.Machine$double.eps*ncol(S)) {
    .dmar_refuse_argument(
      "The variables within a set must be linearly independent.",
      arg = "S"
    )
  }
  chol(S)
}

.canonical_input <- function(data, S, N, keep) {
  if (is.null(S) == is.null(data)) {
    .dmar_refuse_argument("Supply raw data or a covariance matrix.",
      arg = c("data", "S")
    )
  }
  validate_names <- function(labels) {
    if (anyDuplicated(labels) || !all(keep %in% labels)) {
      .dmar_refuse_argument(
        "Each selected variable needs a unique matching name.",
        arg = c(
          "data",
          "S"
        )
      )
    }
  }
  if (!is.null(data)) {
    if (!is.null(N) || !(is.matrix(data) || is.data.frame(data))) {
      .dmar_refuse_argument(
        "Supply a data frame or matrix. The complete rows determine N.",
        arg = "data"
      )
    }
    validate_names(colnames(data))
    selected <- as.data.frame(data[, keep, drop = FALSE])
    ok <- vapply(selected, function(v) {
      is.numeric(v) && is.null(dim(v)) && !any(is.infinite(v))
    }, logical(1))
    if (!all(ok)) .dmar_refuse_argument(
      "Each selected variable must be finite numeric or missing.",
      arg = "data"
    )
    rows <- which(stats::complete.cases(selected))
    if (length(rows) <= length(keep)) {
      .dmar_refuse_argument(
        "More complete cases than selected variables are required.",
        arg = "data"
      )
    }
    m <- as.matrix(selected[rows, , drop = FALSE])
    units <- apply(abs(m), 2L, max)
    units[units == 0] <- 1
    S <- stats::cov(sweep(m, 2L, units, "/"))
    N <- length(rows)
  } else {
    if (!is.matrix(S) || !is.numeric(S) || !is.numeric(N) ||
          length(N) != 1L || !is.finite(N) || N != floor(N) || N <= 0) {
      .dmar_refuse_argument(
        "Supply a named covariance matrix and a positive whole N.",
        arg = c(
          "S",
          "N"
        )
      )
    }
    validate_names(rownames(S))
    validate_names(colnames(S))
    S <- S[keep, keep, drop = FALSE]
    rows <- NULL
  }
  if (any(!is.finite(S)) || any(diag(S) <= 0)) {
    .dmar_refuse_argument(
      "All selected variances must be positive and covariances finite.",
      arg = "S"
    )
  }
  R <- stats::cov2cor(S)
  if (any(!is.finite(R)) || !isSymmetric(unname(R),
        tol = 64*.Machine$double.eps
      ) ||
        min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) <
          -64*.Machine$double.eps*ncol(R)) {
    .dmar_refuse_argument(
      "A symmetric positive semidefinite covariance matrix is required.",
      arg = "S"
    )
  }
  list(correlation = R, rows = rows, N = N)
}
