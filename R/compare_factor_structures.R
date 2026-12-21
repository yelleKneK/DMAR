#' Compare Correlated, Bifactor and Second-Order Measurement Structures
#'
#' Refit three measurement models on the same continuous indicators and
#' cases. The correlated model lets the facets covary. The bifactor model
#' has a general loading and an orthogonal specific loading on each item.
#' The second-order model explains facet correlations by a general factor.
#' Its Schmid--Leiman transformation implies proportional general and
#' specific loadings within each facet. With three first-order factors a
#' proper second-order model can reproduce their correlated solution.
#' For subsequent structural paths, lavaan supports local SAM for
#' higher-order blocks; orthogonal bifactor specifications can invoke its
#' global SAM route. See \code{\link{sem_sam}} for supported structures.
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param data Raw continuous item data, or a fitted lavaan simple-structure
#'   correlated CFA. A fitted CFA supplies its indicator sets, raw cases,
#'   mean structure, estimator and missing-data method. Its log likelihood
#'   and degrees of freedom must be reproduced by the correlated refit.
#' @param factors Named list of at least three disjoint item sets with at
#'   least three indicators each. Omit for fitted-model input.
#' @inheritParams fa_bifactor
#' @return A \code{\link{dmar_tbl}} with one row per model, its fit,
#'   general omega hierarchical, ECV and PUC where applicable. The
#'   \code{indices} attribute gives the general and specific indices with
#'   their intervals. \code{models} holds the full successful parameter
#'   tables including the second-order Schmid--Leiman matrix, and
#'   \code{conditions} the captured warnings and errors. The diagnostic
#'   names a negative error variance and its facet. A failed model keeps
#'   its place in the comparison. A collapsed specific factor with zero
#'   common variance cannot support an interpretation of its specific score.
#'   Hierarchical omega measures general-factor saturation of a sum score.
#'   Robust omega uses a different estimation procedure.
#' @seealso \code{\link{fa_confirmatory}}, \code{\link{fa_bifactor}},
#'   \code{\link{fa_second_order}}
#' @examples
#' sets <- list(
#'   visual = paste0("x", 1:3), textual = paste0("x", 4:6),
#'   speed = paste0("x", 7:9)
#' )
#' compare_factor_structures(lavaan::HolzingerSwineford1939, sets)
#' @export
compare_factor_structures <- function(data, factors = NULL, general = "general",
                                      estimator = "ML", missing = "fiml",
                                      conf_level = 0.95,
                                      rmsea_conf_level = 0.90) {
  .fa_require_lavaan()
  original <- NULL
  case_index <- NULL
  meanstructure <- NULL
  if (inherits(data, "lavaan")) {
    if (!is.null(factors) || !base::missing(estimator) || !base::missing(
      missing
    )) {
      .dmar_refuse_argument(
        base::c(
          "A fitted CFA supplies its own factors, estimator, and ",
          "missing-data method."
        ),
        arg = "data"
      )
    }
    original <- data
    spec <- .structures_fitted_cfa(original)
    case_index <- lavaan::lavInspect(original, "case.idx")
    data <- spec$data
    factors <- spec$factors
    estimator <- spec$estimator
    missing <- spec$missing
    meanstructure <- spec$meanstructure
  }
  if (!is.list(factors) || length(factors) < 3L || is.null(names(factors)) ||
        anyNA(names(factors)) || any(!nzchar(names(factors))) ||
        anyDuplicated(names(factors)) || any(lengths(factors) < 3L)) {
    .dmar_refuse_argument(
      "Name at least three facets with three or more indicators in each.",
      arg = "factors"
    )
  }
  items <- .fa_bifactor_items(factors, general, NULL)
  if (!is.character(estimator) || length(estimator) != 1L ||
        !estimator %in% c("ML", "MLR") || !is.character(missing) ||
        length(missing) != 1L || !missing %in% c("fiml", "ml", "listwise")) {
    .dmar_refuse_argument(
      base::c(
        "The common continuous-data refits support ML or MLR with FIML or ",
        "listwise deletion."
      ),
      arg = c("estimator", "missing")
    )
  }
  .fa_level(conf_level)
  .fa_level(rmsea_conf_level, "rmsea_conf_level")
  data <- .fa_data(data, items)
  rows <- if (missing == "listwise") stats::complete.cases(data) else rowSums(
    !is.na(data)
  ) > 0L
  if (sum(rows) < 3L) .dmar_refuse_argument("Fewer than three usable rows.",
    arg = "data"
  )
  args <- list(
    data = data[rows, , drop = FALSE], factors = factors,
    estimator = estimator, missing = missing, meanstructure =
      meanstructure,
    conf_level = conf_level, rmsea_conf_level = rmsea_conf_level
  )
  functions <- list(
    correlated = fa_confirmatory, bifactor = fa_bifactor,
    second_order = fa_second_order
  )
  extra <- list(
    correlated = list(), bifactor = list(general = general),
    second_order = list(second_order = stats::setNames(list(names(
      factors
    )), general))
  )
  models <- indices <- conditions <- result <- stats::setNames(vector(
    "list",
    3L
  ), names(functions))
  for (name in names(functions)) {
    collect <- .dmar_notes()
    tab <- withCallingHandlers(
      tryCatch(do.call(functions[[name]], c(args, extra[[name]])),
        error = identity
      ),
      warning = function(w) {
        collect(conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    failed <- inherits(tab, "error")
    summary <- .fa_cfa_glance(if (failed) data.frame(
      term = character(),
      estimate = numeric()
    ) else tab)
    if (name == "correlated" && !is.null(original)) {
      if (failed || !isTRUE(all.equal(summary$logLik, as.numeric(lavaan::logLik(
        original
      )),
      tolerance = 1e-7
      )) ||
        !isTRUE(summary$df == unname(lavaan::fitMeasures(original, "df")))) {
        .dmar_refuse_argument(
          base::c(
            "The correlated refit did not reproduce the supplied CFA's ",
            "likelihood and degrees of freedom."
          ),
          arg = "data"
        )
      }
    }
    note <- if (failed) conditionMessage(tab) else .structures_diagnostic(
      tab,
      factors
    )
    if (!failed) {
      models[[name]] <- tab
      keep <- grepl("^(omega(_H|_HS)?_|ECV_|PUC_)", tab$term)
      block <- as.data.frame(tab)[keep, intersect(c(
        "term", "estimate", "se",
        "ci_lower", "ci_upper"
      ), names(tab)),
      drop = FALSE
      ]
      rownames(block) <- NULL
      block$model <- name
      indices[[name]] <- block
    }
    conditions[[name]] <- list(warnings = collect(), error = if (failed) tab)
    take <- function(prefix) {
      if (failed) return(NA_real_)
      tab$estimate[match(paste0(prefix, general), tab$term)]
    }
    result[[name]] <- data.frame(
      model = name,
      status = if (failed) "failed" else if (nzchar(note)) "anomalous" else
        "proper",
      summary[c(
        "chi_square", "df", "p_value", "cfi", "tli", "rmsea", "srmr",
        "AIC", "BIC", "logLik"
      )],
      omega_h = take("omega_H_"), ecv = take("ECV_"), puc = take("PUC_"),
      diagnostic = if (nzchar(note)) note else NA_character_, stringsAsFactors =
        FALSE
    )
  }
  out <- do.call(rbind, unname(result))
  attr(out, "models") <- models
  attr(out, "indices") <- do.call(rbind, unname(indices))
  attr(out, "conditions") <- conditions
  attr(out, "sample_basis") <- list(
    rows = if (is.null(case_index)) which(
      rows
    ) else case_index[rows], N = sum(rows), items = items,
    estimator = estimator, missing = missing
  )
  .as_dmar_tbl(out)
}

.structures_diagnostic <- function(tab, factors) {
  bad <- attr(tab, "improper", exact = TRUE)
  if (is.null(bad)) {
    # The correlated CFA table exposes its item error variances by term.
    # The bifactor and second-order tables also provide a named attribute.
    names_by_facet <- lapply(names(factors), function(f) {
      stats::setNames(
        paste0("psi_", f, "_", seq_along(factors[[f]])),
        factors[[f]]
      )
    })
    terms <- do.call(c, unname(names_by_facet))
    errors <- stats::setNames(
      tab$estimate[match(terms, tab$term)],
      names(terms)
    )
    bad <- errors[is.finite(errors) & errors < 0]
  }
  notes <- character()
  for (item in names(bad)) {
    facet <- names(factors)[vapply(
      factors, function(items) item %in% items,
      logical(1)
    )]
    notes <- c(
      notes,
      sprintf(
        "Item %s in facet %s has a negative residual variance (%.4g).",
        item, facet, bad[[item]]
      )
    )
  }
  second <- attr(tab, "improper_second_order", exact = TRUE)
  if (length(second)) {
    notes <- c(
      notes,
      paste0(
        "The second-order solution reaches an inadmissible boundary for ",
        paste(names(second), collapse = ", "), "."
      )
    )
  }
  for (facet in names(factors)) {
    sl <- attr(tab, "schmid_leiman", exact = TRUE)
    loadings <- if (!is.null(sl)) {
      sl$group_loading[sl$factor == facet]
    } else if (!is.null(attr(tab, "general", exact = TRUE))) {
      tab$estimate[match(
        paste0("lambda_", facet, "_", seq_along(factors[[
          facet
        ]])),
        tab$term
      )]
    }
    if (length(loadings) && all(is.finite(loadings)) && all(loadings == 0)) {
      notes <- c(
        notes,
        sprintf(
          "Facet %s (%s) has zero specific common variance.",
          facet, paste(factors[[facet]],
            collapse = ", "
          )
        )
      )
    }
  }
  paste(notes, collapse = " ")
}

.structures_fitted_cfa <- function(fit) {
  opts <- lavaan::lavInspect(fit, "options")
  pt <- lavaan::parTable(fit)
  observed <- lavaan::lavNames(fit, "ov")
  lv <- lavaan::lavNames(fit, "lv")
  load <- pt[pt$op == "=~", , drop = FALSE]
  cov <- pt[pt$op == "~~" & pt$lhs != pt$rhs, , drop = FALSE]
  call <- lavaan::lavInspect(fit, "call")
  estimator <- opts$estimator.orig %||% opts$estimator
  likelihood <- opts$likelihood %||% "normal"
  allowed <- c("=~", "~~", "~1")
  if (!isTRUE(lavaan::lavInspect(fit, "converged")) ||
    !identical(lavaan::lavInspect(fit, "ngroups"), 1L) ||
    !estimator %in% c("ML", "MLR") || !identical(likelihood, "normal") ||
    !opts$missing %in% c("ml", "listwise") ||
    length(lavaan::lavNames(fit, "ov.ord")) || length(.sem_aux_names(fit)) ||
    any(c(
      "cluster", "sampling.weights", "sampling_weights",
      "constraints"
    ) %in% names(call)) ||
    any(!pt$op %in% allowed) || anyDuplicated(load$rhs) ||
    !setequal(observed, load$rhs) || !setequal(lv, load$lhs) ||
    nrow(cov) != choose(length(lv), 2L) ||
    any(!cov$lhs %in% lv | !cov$rhs %in% lv | cov$free == 0L)) {
    .dmar_refuse_argument(
      base::c(
        "Supply a converged, single-group continuous ML or MLR CFA with ",
        "one loading per item, free facet correlations and independent ",
        "item residuals."
      ),
      arg = "data"
    )
  }
  data <- lavaan::lavInspect(fit, "data")
  if (!is.matrix(data) || nrow(data) < 3L) {
    .dmar_refuse_argument("The fitted CFA must contain its raw item responses.",
      arg = "data"
    )
  }
  list(
    data = as.data.frame(data), factors = split(load$rhs, factor(load$lhs,
      levels = lv
    )),
    estimator = estimator, missing = if (opts$missing == "ml") "fiml" else
      "listwise",
    meanstructure = isTRUE(opts$meanstructure)
  )
}
