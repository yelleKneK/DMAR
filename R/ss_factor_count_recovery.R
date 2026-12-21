#' Plan a Study for Recovery of a Factor Count
#'
#' Generate jointly normal factors with correlation matrix
#' \code{phi} and independent normal item residuals. Residual variances
#' set each item variance to one. Optional thresholds discretize the
#' item responses. Each generated study is analyzed by
#' \code{\link{factor_count}} with ML for continuous items or WLSMV for
#' ordered items. The design specifies a generating model; unmodeled
#' population error and missingness are outside this simulation.
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param loadings Numeric matrix of standardized population pattern
#'   coefficients, one row per item and one column per factor.
#' @param N Integer vector of candidate sample sizes.
#' @param phi Positive-definite population factor correlation matrix,
#'   in the order of the loading columns. Defaults to independent factors.
#' @param thresholds Optional list of strictly increasing finite normal
#'   thresholds for each item, in loading-row order. Each item has one
#'   more category than threshold.
#' @param max_factors Largest candidate count. Defaults to one beyond
#'   the population count when identified. At least two counts must be
#'   estimable.
#' @param rules Character vector of decision rules. \code{"bic"} picks
#'   the unique smallest BIC, \code{"rmsea_change"} the last count with
#'   an adjacent reduction of at least .015 (one when none qualifies).
#'   \code{"finch_rmsea"} evaluates successive adjacent reductions and
#'   stops at the first one smaller than .015, retaining the preceding
#'   count (Finch, 2020). An unavailable comparison before that stop
#'   gives an unavailable decision. \code{"parallel_analysis"} uses
#'   DMAR's 95th-percentile common-factor reference count. \code{"bic_and_pa"}
#'   requires agreement of BIC and
#'   parallel analysis. Continuous defaults are BIC and RMSEA change.
#'   The ordinal default is RMSEA change. BIC requires likelihood fits.
#'   The BIC and last-gain rules require proper fits and defined
#'   criteria for all candidates. A disagreement or unavailable decision
#'   counts as a failure to recover the generating count.
#' @param replications Number of independent simulated studies per N.
#' @inheritParams parallel_analysis
#' @param G Reference datasets per parallel analysis, when requested.
#' @param conf_level Confidence level for the Wilson intervals describing
#'   Monte Carlo uncertainty.
#' @param seed Optional seed. An explicit seed restores the caller's RNG.
#' @param progress Optional callback of attempted studies and total studies.
#' @return A \code{\link{dmar_tbl}} with unconditional recovery
#'   probabilities, Monte Carlo standard errors and Wilson limits for each
#'   candidate N and rule. \code{evaluable} counts defined decisions.
#'   \code{decisions} records each simulated study, including unavailable
#'   decisions and fit diagnostics. The \code{design} attribute records
#'   the generating structure and simulation settings.
#' @references Finch, W. H. (2020). Using fit statistic differences to
#'   determine the optimal number of factors to retain in an exploratory
#'   factor analysis. Educational and Psychological Measurement, 80, 217-241.
#'   \doi{10.1177/0013164419865769}.
#' @examples
#' L <- kronecker(diag(2), matrix(.7, nrow = 3))
#' # Two studies illustrate the returned counts. A planning run needs
#' # enough replications for the desired Monte Carlo precision.
#' ss_factor_count_recovery(L, N = 100L, max_factors = 2L, replications = 2L)
#' @export
ss_factor_count_recovery <- function(loadings, N, phi = NULL, thresholds = NULL,
                                     max_factors = NULL, rules = NULL,
                                     replications = 200L, G = 200L,
                                     conf_level = 0.95, seed = NULL,
                                     progress = NULL, communality = "ml") {
  communality <- .pa_communality(communality)
  .fa_require_lavaan()
  .dmar_check_seed(seed)
  progress <- .check_progress(progress)
  .sem_probability(conf_level, "conf_level")
  .sem_scalar(replications, "replications", 2L, integer = TRUE)
  .dmar_check_count(G, "G", min = 0L)
  if (!is.numeric(N) || !length(N) || any(!is.finite(N)) || any(N < 3) ||
        any(N != floor(N)) || anyDuplicated(N)) {
    .dmar_refuse_argument(
      "'N' must give distinct integer sample sizes of at least three.",
      arg = "N"
    )
  }
  if (!is.matrix(loadings) || !is.numeric(loadings) || any(!is.finite(
    loadings
  )) ||
    !ncol(loadings) || nrow(loadings) < 4 || qr(loadings)$rank < ncol(
    loadings
  )) {
    .dmar_refuse_argument(
      "'loadings' must be a finite, full-column-rank item by factor matrix.",
      arg = "loadings"
    )
  }
  p <- nrow(loadings)
  k <- ncol(loadings)
  if (is.null(phi)) phi <- diag(k)
  if (!is.matrix(phi) || !is.numeric(phi) ||
        !identical(dim(phi), c(k, k)) || any(!is.finite(phi)) ||
        !isTRUE(all.equal(unname(phi), unname(t(phi)))) ||
        any(abs(diag(phi) - 1) > 1e-8) ||
        min(eigen(phi, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    .dmar_refuse_argument(
      "'phi' must be a positive-definite factor correlation matrix.",
      arg = "phi"
    )
  }
  unique_var <- 1 - rowSums((loadings %*% phi)*loadings)
  if (any(unique_var <= 0)) {
    .dmar_refuse_argument("Each item must have positive residual variance.",
      arg = "loadings"
    )
  }
  if (!is.null(thresholds) && (!is.list(thresholds) || length(
    thresholds
  ) != p ||
    any(!vapply(thresholds, function(x) {
      is.numeric(x) && length(x) > 0L &&
        all(is.finite(x)) && all(diff(x) > 0)
    }, logical(1))))) {
    .dmar_refuse_argument(
      "Supply one ordered vector of finite, distinct thresholds per item.",
      arg = "thresholds"
    )
  }
  candidates <- seq_len(p)
  feasible <- candidates[(p - candidates)^2 - (p + candidates) >= 0]
  if (is.null(max_factors)) max_factors <- min(k + 1L, max(feasible))
  if (!is.numeric(max_factors) || length(max_factors) != 1L ||
        !max_factors %in% feasible || max_factors < max(2L, k)) {
    .dmar_refuse_argument(
      base::c(
        "The candidate counts must include the population count and ",
        "identify at least two solutions."
      ),
      arg = "max_factors"
    )
  }
  ordinal <- !is.null(thresholds)
  if (is.null(rules)) rules <- if (ordinal) "rmsea_change" else c(
    "bic",
    "rmsea_change"
  )
  allowed <- c(
    "parallel_analysis", "rmsea_change", "finch_rmsea",
    if (!ordinal) c("bic", "bic_and_pa")
  )
  if (!is.character(rules) || !length(rules) || anyDuplicated(rules) ||
        any(!rules %in% allowed)) {
    .dmar_refuse_argument(
      paste(
        "Supported rules for this design:",
        paste(allowed, collapse = ", ")
      ),
      arg = "rules"
    )
  }
  reference <- any(rules %in% c("parallel_analysis", "bic_and_pa"))
  if (reference && G < 200L) {
    .dmar_refuse_argument(
      "The 95th-percentile reference requires at least 200 datasets.",
      arg = "G"
    )
  }
  .dmar_local_seed(seed)
  factor_root <- chol(phi)
  attempts <- as.double(length(N))*replications
  if (attempts > .Machine$integer.max) {
    .dmar_refuse_argument(
      "Too many simulated studies for the requested design.",
      arg = "replications"
    )
  }
  decisions <- vector("list", attempts)
  index <- 0L
  for (n in N) {
    for (r in seq_len(replications)) {
      latent_scores <- matrix(stats::rnorm(n*k), n) %*% factor_root
      residual <- sweep(matrix(stats::rnorm(n*p), n), 2L, sqrt(unique_var), "*")
      x <- as.data.frame(latent_scores %*% t(loadings) + residual)
      names(x) <- paste0("x", seq_len(p))
      if (ordinal) {
        x[] <- Map(function(v, cuts) findInterval(v, cuts) + 1L, x, thresholds)
      }
      collect <- .dmar_notes()
      count <- tryCatch(withCallingHandlers(
        factor_count(x,
          max_factors = max_factors,
          estimator = if (ordinal) "WLSMV" else "ML",
          ordered = if (ordinal) names(x) else NULL,
          missing = "listwise", G = if (reference) G else 0L,
          communality = communality
        ),
        warning = function(w) {
          collect(conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ), error = identity)
      notes <- collect()
      picks <- rep(NA_integer_, length(rules))
      if (inherits(count, "error")) {
        notes <- c(notes, conditionMessage(count))
      } else {
        pa <- attr(count, "method")[["suggested_factors"]]
        if (is.null(pa)) pa <- NA_integer_
        proper <- all(count$solution == "proper")
        if (!proper) {
          failed <- which(count$solution != "proper")
          notes <- c(notes, sprintf(
            "%d-factor solution: %s",
            count$factors[failed], count$solution[
              failed
            ]
          ))
        }
        bic <- rmsea <- NA_integer_
        if (proper && all(is.finite(count$bic))) {
          best <- which(count$bic == min(count$bic))
          if (length(best) == 1L) bic <- count$factors[best]
        }
        if (proper && all(is.finite(count$rmsea))) {
          rmsea <- max(c(1L, count$factors[which(count$delta_rmsea >= 0.015)]))
        }
        # Finch stops as soon as the adjacent gain falls below .015.
        # A later large gain or later failed fit does not change that stop.
        delta <- count$delta_rmsea[-1L]
        first <- match(TRUE, !is.finite(delta) | delta < 0.015)
        finch <- if (is.na(first)) {
          count$factors[length(count$factors)]
        } else if (is.finite(delta[first])) {
          count$factors[first]
        } else {
          NA_integer_
        }
        consensus <- if (isTRUE(bic == pa)) bic else NA_integer_
        picks <- c(
          bic = bic, parallel_analysis = pa, rmsea_change = rmsea,
          finch_rmsea = finch, bic_and_pa = consensus
        )[rules]
      }
      index <- index + 1L
      decisions[[index]] <- data.frame(
        N = n, replication = r, rule = rules,
        selected = as.integer(picks), diagnostic = paste(unique(notes),
          collapse = " "
        )
      )
      .boot_progress(progress, index, as.integer(attempts))
    }
  }
  decisions <- do.call(rbind, decisions)
  rows <- split(decisions, list(
    factor(decisions$N, levels = N),
    factor(decisions$rule, levels = rules)
  ),
  drop = TRUE
  )
  out <- do.call(rbind, lapply(rows, function(z) {
    n <- nrow(z)
    recovered <- sum(z$selected == k, na.rm = TRUE)
    probability <- recovered/n
    ci <- ci_proportion(successes = recovered, N = n, conf_level = conf_level)
    data.frame(
      N = z$N[1L], rule = z$rule[1L], attempted = n,
      evaluable = sum(!is.na(z$selected)), recovered = recovered,
      probability = probability,
      mc_se = sqrt(probability*(1 - probability)/n),
      ci_lower = ci$value[ci$term == "ci_lower"], ci_upper = ci$value[
        ci$term == "ci_upper"
      ]
    )
  }))
  rownames(out) <- NULL
  attr(out, "decisions") <- decisions
  attr(out, "design") <- list(
    loadings = loadings, phi = phi,
    thresholds = thresholds,
    N = N, max_factors = max_factors, G = if (reference) G else 0L,
    rules = rules, replications = replications, seed = seed,
    communality = communality
  )
  .as_dmar_tbl(out, conf_level = conf_level)
}
