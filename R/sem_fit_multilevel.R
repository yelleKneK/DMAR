#' Level-Specific Fit of Two-Level Covariance Models
#'
#' Fits the within- and between-cluster models separately by saturating
#' the opposite level. At each level a second fit saturates the opposite
#' level and imposes independence at the level of interest, providing
#' that level's reference for CFI (Ryu & West, 2009).
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param within_model,between_model One lavaan covariance-model string
#'   per level without a level header. Both must use the same continuous
#'   observed variables. Means are unrestricted at the between level.
#'   Constraints coupling the two levels cannot survive separate saturation.
#' @param data A data frame of complete observations on the model variables.
#' @param cluster The name of a column in \code{data} identifying clusters.
#' @details For \eqn{N} records in \eqn{J} independent clusters, RMSEA
#'   divides excess chi-square per degree of freedom by \eqn{N-J}
#'   within clusters and by \eqn{J} between clusters. CFI uses the
#'   partially saturated independence model specific to each level.
#'   The estimates assume an ordinary continuous, normal-theory two-level
#'   likelihood. Small cluster counts can produce imprecise between-level
#'   statistics or an inadmissible between-level covariance.
#' @return A table containing \code{level}, \code{N}, \code{clusters},
#'   \code{multiplier}, \code{chisq}, \code{df}, \code{p_value},
#'   \code{baseline_chisq}, \code{baseline_df}, \code{rmsea},
#'   \code{cfi} and level-specific \code{srmr}. An attribute
#'   \code{covariance_residuals} gives the observed minus implied covariance
#'   matrix on each level. The \code{fits} attribute holds the four
#'   fitted models. With zero target df the test and RMSEA are undefined.
#' @references Ryu, E., & West, S. G. (2009). Level-specific evaluation of
#'   model fit in multilevel structural equation modeling. \emph{Structural
#'   Equation Modeling, 16}, 583--601. \doi{10.1080/10705510903203466}
#' @examples
#' m1 <- "fw =~ y1 + y2 + y3"
#' m2 <- "fb =~ y1 + y2 + y3"
#' sem_fit_multilevel(m1, m2, lavaan::Demo.twolevel, "cluster")
#' @export
sem_fit_multilevel <- function(within_model, between_model, data, cluster) {
  .fa_require_lavaan()
  if (!is.data.frame(data) || anyDuplicated(names(data)) ||
        !is.character(cluster) || length(cluster) != 1L || is.na(cluster) ||
        !cluster %in% names(data)) {
    .dmar_refuse_argument("Supply a data frame and its cluster column name.",
                          arg = c("data", "cluster"))
  }
  parse_model <- function(model) {
    if (!is.character(model) || length(model) != 1L || is.na(model)) {
      .dmar_refuse_argument("Supply a covariance-model string per level.",
                            arg = c("within_model", "between_model"))
    }
    pt <- lavaan::lavaanify(model)
    if (!nrow(pt) || any(!pt$op %in% c("=~", "~~", "~")) ||
          any(pt$block != 1L)) {
      .dmar_refuse_argument("Specify covariance models without level headers.",
                            arg = c("within_model", "between_model"))
    }
    pt
  }
  w <- parse_model(within_model)
  b <- parse_model(between_model)
  if (length(intersect(w$label[nzchar(w$label)], b$label[nzchar(b$label)]))) {
    .dmar_refuse_argument("Separate fits cannot retain cross-level labels.",
                          arg = c("within_model", "between_model"))
  }
  items <- lavaan::lavNames(w, "ov")
  if (length(items) < 2L || !setequal(items, lavaan::lavNames(b, "ov")) ||
        !all(items %in% names(data)) || cluster %in% items) {
    .dmar_refuse_argument("Both levels must model the same observed variables.",
                          arg = c("within_model", "between_model"))
  }
  d <- data[, c(items, cluster), drop = FALSE]
  if (!all(vapply(d[items], is.numeric, logical(1L))) ||
        any(!is.finite(as.matrix(d[items]))) || anyNA(d[[cluster]])) {
    .dmar_refuse_argument("The models require complete numeric observations.",
                          arg = "data")
  }
  sizes <- table(droplevels(factor(d[[cluster]])))
  J <- length(sizes)
  N <- nrow(d)
  if (J <= length(items) || N - J < length(items)) {
    .dmar_refuse_argument("Too few clusters or within-cluster records.",
                          arg = "cluster")
  }
  # The ML independence model retains each variance. State every off-diagonal
  # explicitly so that automatic covariances cannot change this reference.
  vec <- seq_along(items)
  reference <- function(independent) {
    vapply(vec, function(i) {
      rhs <- items[i:length(items)]
      if (independent && length(rhs) > 1L) rhs[-1L] <- paste0("0*", rhs[-1L])
      paste(items[i], "~~", paste(rhs, collapse = " + "))
    }, character(1L))
  }
  saturated <- reference(FALSE)
  independent <- reference(TRUE)
  fit <- function(within, between) {
    syntax <- paste(c("level: 1", within, "level: 2", between), collapse = "\n")
    result <- lavaan::sem(syntax, data = d, cluster = cluster, fixed.x = FALSE,
                          meanstructure = TRUE, estimator = "ML")
    .sem_fit_check(result)
    result
  }
  models <- list(within = list(target = fit(within_model, saturated),
                               baseline = fit(independent, saturated)),
                 between = list(target = fit(saturated, between_model),
                                baseline = fit(saturated, independent)))
  summary <- lapply(seq_along(models), function(i) {
    rr <- models[[i]]
    level <- names(models)[i]
    target <- lavaan::fitMeasures(rr$target, c("chisq", "df",
                                               paste0("srmr_", level)))
    null <- lavaan::fitMeasures(rr$baseline, c("chisq", "df"))
    mult <- c(N - J, J)[i]
    df <- unname(target["df"])
    chisq <- unname(target["chisq"])
    excess <- max(chisq - df, 0)
    den <- max(excess, null["chisq"] - null["df"])
    data.frame(level = level, N = N, clusters = J, multiplier = mult,
               chisq = chisq, df = df,
               p_value = if (df > 0) {
                 stats::pchisq(chisq, df, lower.tail = FALSE)
               } else {
                 NA_real_
               },
               baseline_chisq = unname(null["chisq"]),
               baseline_df = unname(null["df"]),
               rmsea = if (df > 0) sqrt(excess/(df*mult)) else NA_real_,
               cfi = if (den > 0) 1 - excess/den else NA_real_,
               srmr = unname(target[3L]))
  })
  residuals <- lapply(seq_along(models), function(i) {
    f <- models[[i]]$target
    observed <- lavaan::lavInspect(f, "sampstat")[[i]]$cov
    implied <- lavaan::lavInspect(f, "implied")[[i]]$cov
    observed[items, items] - implied[items, items]
  })
  out <- do.call(rbind, summary)
  attr(out, "fits") <- models
  attr(out, "covariance_residuals") <- stats::setNames(residuals, names(models))
  .as_dmar_tbl(out, p_terms = "p_value")
}
