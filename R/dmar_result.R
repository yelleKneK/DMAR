.DMAR_FAMILY_FACT_FIELDS <- list(
  dmar_mediation_mbco = c(
    "x", "y", "aic", "bic", "deviance", "R2", "optimizer",
    "n_par"
  ),
  dmar_factor_congruence = c(
    "congruence_matrix", "items", "match", "loadings",
    "inputs"
  ),
  dmar_factor_count = "map",
  dmar_factor_scores = c("methods", "scored_from"),
  dmar_fa_confirmatory = "model",
  dmar_fa_exploratory = c("variance_accounted", "point_estimates_only"),
  dmar_fa_bifactor = c("factors", "equal", "general", "general_only"),
  dmar_fa_second_order = c(
    "factors", "equal", "general", "structural_df",
    "second_order"
  ),
  dmar_measurement_alignment = c(
    "R2_intercepts", "R2_loadings", "R2_total",
    "alignment", "converged", "epsilon", "n_optima",
    "n_starts", "simplicity_function"
  ),
  dmar_parallel_analysis = "suggested_factors",
  dmar_dmacs = c("focal", "mean_focal", "sd_focal", "reference"),
  dmar_content_validity = c("s_cvi_ave", "s_cvi_ua")
)

# The preserved columns use normal R copy-on-modify semantics. A saved fit is
# compared to those columns directly, without reserializing it on another R.
.dmar_result_facts <- function(x, stored = NULL) {
  keep <- c(
    "conf_level", "credible_level", "ci_method", "ci_estimate",
    "ci_source", "p_terms", "p_sentence", "tail_areas", "confidence_set",
    "nnt_set",
    "nnt_confidence_set", "group_labels", "ci_adjustment", "p_adjustment",
    "interval_degenerate", "rmsea_conf_level", "prior",
    "analysis_note", "analysis_notes", "h1_diagnostic", "fit_columns",
    "fit_rows", "two_stage", "fit_indices", "model_test", "test",
    "estimator", "ordered", "missing", "method", "coefficient", "denominator",
    "alternative", "statistic_name", "transformation",
    "metric", "omega_metric", "improper", "improper_second_order",
    "noncentral_reference",
    "se_type", "wald_df", "wald_df_rows", "wald_calibration_note",
    "bootstrap_status", "B", "B_used", "B_required", "D", "D_used",
    "D_required", "G", "G_used", "G_required", "n_dropped",
    "prior_family", "interval", "ci_method_requested", "bootstrap_scope",
    "ss_type", "estimand_notes", "effect_size_inference", "no_interval",
    "slope_diagnostic", "target_proportions", "contrast_covariance",
    "linear_functions", "error_ms", "error_df",
    "power_criterion", "planning_method", "mean_width_mc_se",
    "assurance_method", "assurance_probability", "assurance_mc_se",
    "true_kurtosis", "fmi", "missing_prop", "mean_realized_fmi",
    "n_realized_fmi", "necessary_N_complete", "N", "N_used", "N_excluded",
    "N_incomplete", "aux", "auxiliary", "ngroups", "groups", "information",
    "source_estimator", "source_se", "factor", "group", "vcov_basis",
    "vcov_supplied", "residual_covariances", "maximal_reliability",
    "test_distribution", "test_df", "criterion", "is_satisfied",
    "variance_unusable", "floor", "df_complete", "m", "simultaneous",
    "fixed_terms", "measured_terms", "fieller_set", "adjust", "var_equal"
  )
  families <- intersect(class(x), names(.DMAR_FAMILY_FACT_FIELDS))
  keep <- c(keep, unlist(.DMAR_FAMILY_FACT_FIELDS[families], use.names = FALSE))
  if (!is.null(stored)) {
    # An assembled plain table restores the reporting facts for its selected
    # result even when it no longer carries that result's family class.
    family_fields <- unlist(.DMAR_FAMILY_FACT_FIELDS, use.names = FALSE)
    keep <- union(keep, intersect(names(stored), family_fields))
  }
  at <- attributes(x)
  facts <- at[intersect(keep, names(at))]
  # Retain the fields that explain how many fits succeeded, the rows
  # used, and the qualifications presented with the result. The raw
  # bootstrap draws and attached fitted models are not reporting facts.
  fields <- list(
    counts = c("attempted", "usable", "failed", "boundary"),
    resampling = c("exact", "n_arrangements", "n_resamples_used"),
    simulation = c(
      "attempted", "returned", "failed", "denominator",
      "width_target_probability", "width_target_mc_ci", "n_redrawn",
      "n_infinite_width", "first_failure", "n_clusters", "cluster_size",
      "width", "width_mc_ci",
      "failure_reasons", "failure_messages"
    ),
    comparison = c("footer", "N", "criterion", "two_stage_reestimated"),
    imputation = c(
      "impute", "imputations_point", "imputations_rule",
      "imputations_floor", "imputations_replicate", "fmi",
      "fmi_ci_upper", "widening", "polr_fallbacks", "status_summary"
    ),
    residual_cor = c("largest", "items", "saturated"),
    bootstrap = c(
      "attempted", "returned", "failed", "improper", "improper_kept",
      "undetermined", "not_converged", "too_few_cases", "n_dropped",
      "required", "bootstrap_status", "reasons", "error_messages",
      "interval_withheld", "minimum_returned", "no_solution",
      "refit_failed", "require_half", "bca_withheld", "caution", "bias",
      "factors_with_intervals", "improper_kept_by_factor", "improper_rule",
      "target_returned", "target_withheld", "maximal_reliability_returned"
    ),
    sem_fit = c(
      "estimator", "test", "missing", "fit_indices", "two_stage_rows",
      "version", "version_reason", "correction", "N", "groups", "B",
      "B_used", "B_failed", "B_improper", "B_required", "bootstrap_status",
      "footer"
    ),
    sem_information = c(
      "estimator", "test", "missing", "two_stage_rows", "version",
      "version_reason", "correction", "N", "groups", "footer"
    )
  )
  for (container in intersect(names(fields), names(at))) {
    entry <- at[[container]]
    if (!is.list(entry)) next
    present <- intersect(fields[[container]], names(entry))
    if (length(present)) facts[[container]] <- entry[present]
  }
  simulation <- at[["simulation"]]
  search <- if (is.list(simulation)) simulation[["search"]]
  if (is.list(search)) {
    present <- intersect(c(
      "n_designs", "attempted", "returned", "failed",
      "failure_reasons", "failure_messages", "warnings"
    ), names(search))
    if (length(present)) facts[["simulation"]][["search"]] <- search[present]
  }
  bs <- at[["bootstrap"]]
  jackknife <- if (is.list(bs)) bs[["jackknife"]]
  if (is.list(jackknife)) {
    jk_fields <- c(
      "attempted", "returned", "failed", "improper", "no_solution",
      "not_converged", "reasons", "error_messages", "undetermined"
    )
    present <- intersect(jk_fields, names(jackknife))
    if (length(present)) facts[["bootstrap"]][["jackknife"]] <- jackknife[
      present
    ]
  }
  if (
    is.list(bs) &&
      (inherits(x, "dmar_ci_bifactor") ||
         !is.null(stored[["bootstrap"]][["maximal_reliability_returned"]]))
  ) {
    maximal <- .bifactor_boot_max_returned(bs)
    if (!is.null(maximal)) facts[["bootstrap"]][[
      "maximal_reliability_returned"
    ]] <- maximal
  }
  if (is.list(at[["imputation"]]) && is.character(at[["imputation"]][[
    "status"
  ]])) {
    facts[["imputation"]][["status_summary"]] <-
      .omega_c_mi_status_summary(at[["imputation"]][["status"]])
  }
  if (inherits(x, "dmar_common_method_adjusted_r") || "adjusted" %in% names(
    stored
  )) {
    adjusted <- at[["adjusted"]]
    # glance() reports how many marker corrections were fitted. Each original
    # list element is a full correlation matrix; the marker labels suffice.
    if (is.list(adjusted)) facts[["adjusted"]] <- names(adjusted)
    if (!is.null(stored) && is.character(adjusted)) facts[["adjusted"]] <-
      adjusted
  }
  # Copies of these tables contain only the displayed columns. A nested
  # fitted object, simulation matrix or original-result record is excluded.
  tables <- list(
    wald_df_table = c(
      "term", "df", "reason", "floor", "status", "N", "fmi",
      "k", "rule"
    ),
    patterns = c(
      "pattern", "n", "group", "factor", "items_observed",
      "items", "determinacy_regression", "determinacy_bartlett",
      "min_score_correlation"
    )
  )
  if (inherits(x, "dmar_fa_exploratory") || "fit_measures" %in% names(stored)) {
    tables[["fit_measures"]] <- c("term", "value")
  }
  for (nm in intersect(names(tables), names(at))) {
    tab <- at[[nm]]
    if (is.data.frame(tab)) {
      cols <- intersect(tables[[nm]], names(tab))
      facts[[nm]] <- structure(.dmar_result_columns(tab, cols),
        class = "data.frame",
        row.names = .set_row_names(nrow(tab))
      )
    }
  }
  facts
}

.dmar_result_columns <- function(x, cols) {
  stats::setNames(lapply(cols, function(nm) x[[nm, exact = TRUE]]), cols)
}

# Match the row extraction that [.data.frame uses for matrix columns.
.dmar_fitted_rows <- function(column, index) {
  if (length(dim(column)) == 2L) column[index, , drop = FALSE] else column[
    index
  ]
}

.dmar_seal_result <- function(x) {
  if (!inherits(x, "dmar_tbl")) {
    return(x)
  }
  nr <- nrow(x)
  facts <- .dmar_result_facts(x)
  previous <- attr(x, "original_result", exact = TRUE)
  generated <- previous[["generated"]]
  metadata <- facts[intersect(names(facts), c(
    "conf_level", "credible_level",
    "ci_method"
  ))]
  tails <- facts[["tail_areas"]]
  if (length(tails) == 2L) {
    metadata[["alpha_lower"]] <- tails[[1L]]
    metadata[["alpha_upper"]] <- tails[[2L]]
  }
  for (nm in names(metadata)) {
    if ((!nm %in% names(x) || nm %in% generated) &&
          length(metadata[[nm]]) == 1L && is.atomic(metadata[[nm]])) {
      x[[nm]] <- rep(unname(metadata[[nm]]), nr)
      generated <- union(generated, nm)
    }
  }
  cols <- sort(setdiff(names(x), "result_id"), method = "radix")
  original <- .dmar_result_columns(x, cols)
  # Constructors may attach new reporting facts to an already sealed table.
  # Reuse the original identifier when its values and qualifications agree.
  if (is.list(previous) && identical(previous[["columns"]], original) &&
        identical(previous[["facts"]], facts) &&
        identical(x[["result_id"]], rep.int(previous[["id"]], nr))) {
    return(x)
  }
  id <- unname(tools::md5sum(bytes = serialize(list(original, facts), NULL)))
  x[["result_id"]] <- rep.int(id, nr)
  attr(x, "original_result") <- list(
    columns = original, facts = facts,
    id = id, generated = generated
  )
  x
}

.dmar_result_refuse <- function(reason) {
  .dmar_refuse(
    c(
      "Cannot report this fitted result. ", reason,
      " Use the original fit, or rerun the analysis."
    ),
    "result_invalid"
  )
}

# dplyr::bind_rows() rebuilds a stack with the class and the single record
# of its first table, so the rows of the other results arrive under a
# record that is not theirs. Name that, and the two ways of stacking that
# work, before the checks that would report a missing record or changed
# columns. A stack made by rbind() keeps a record for each result in its
# identifiers and is not refused here.
.dmar_refuse_borrowed_record <- function(x, ids) {
  record <- attr(x, "original_result", exact = TRUE)
  registry <- attr(ids, "original_results", exact = TRUE)
  own <- if (is.list(record)) record[["id"]]
  if (!is.character(ids) || !is.null(registry) || !is.character(own) ||
        length(own) != 1L) {
    return(invisible(NULL))
  }
  if (any(!is.na(ids) & ids != own)) {
    .dmar_result_refuse(paste(
      "The rows include another result under this result's record, as",
      "dplyr::bind_rows() stacks results. Stack results with rbind(), or",
      "bind their as.data.frame() copies."
    ))
  }
  invisible(NULL)
}

.dmar_verified_result <- function(x) {
  if (!inherits(x, c("dmar_tbl", "dmar_tidy_result")) && !"result_id" %in%
        names(x)) {
    return(x)
  }
  ids <- x[["result_id", exact = TRUE]]
  if (is.null(ids)) {
    .dmar_result_refuse(
      "The result identifier or its original record is missing."
    )
  }
  .dmar_refuse_borrowed_record(x, ids)
  if (!is.character(ids) || length(ids) != nrow(x) || !length(ids) || anyNA(
    ids
  ) ||
    length(unique(ids)) != 1L) {
    .dmar_result_refuse("The rows do not identify a single fitted result.")
  }
  record <- attr(x, "original_result", exact = TRUE)
  registry <- attr(ids, "original_results", exact = TRUE)
  if (!is.null(registry)) {
    if (!is.list(registry)) .dmar_result_refuse(
      "The saved result records are invalid."
    )
    record <- registry[[ids[[1L]], exact = TRUE]]
    attr(x, "original_result") <- record
    # A plain stack has no single fit's table attributes. Restore the
    # original qualifications of the selected result before reporting.
    if (is.list(record)) {
      facts <- record[["facts"]]
      for (nm in setdiff(names(facts), names(attributes(x)))) {
        attr(x, nm) <- facts[[nm, exact = TRUE]]
      }
    }
  }
  if (!is.list(record) || is.null(record[["columns"]]) ||
        !identical(ids[[1L]], record[["id"]])) {
    .dmar_result_refuse(
      "The result identifier or its original record is missing."
    )
  }
  original <- record[["columns"]]
  cols <- names(original)
  if (anyDuplicated(names(x)) || !setequal(cols, setdiff(
    names(x),
    "result_id"
  ))) {
    .dmar_result_refuse("The fitted columns have changed.")
  }
  now <- .dmar_result_columns(x, cols)
  restored <- if (!is.null(registry)) record[["facts"]]
  if (!identical(record[["facts"]], .dmar_result_facts(x, restored))) {
    .dmar_result_refuse("Inferential metadata have changed.")
  }
  if (identical(now, original)) {
    return(x)
  }

  # A unique scientific key is enough to align most tables. For repeated
  # labels, compare each complete record and use each original at most once.
  n <- NROW(original[[1L]])
  keys <- intersect(c("term", "level", "parameter", "factors"), cols)
  keys <- keys[!vapply(original[keys], anyDuplicated, integer(1L))]
  if (length(keys)) {
    key <- keys[[1L]]
    idx <- match(now[[key]], original[[key]])
  } else {
    unused <- seq_len(n)
    idx <- integer(nrow(x))
    for (i in seq_len(nrow(x))) {
      possible <- unused
      for (nm in cols) {
        if (is.atomic(original[[nm]]) && is.null(dim(original[[nm]]))) {
          vals <- original[[nm]][unused]
          value <- now[[nm]][i]
          keep <- if (is.na(value)) is.na(vals) else !is.na(vals) & vals ==
            value
          possible <- unused[keep]
          if (length(possible) < length(unused)) break
        } else {
          possible <- unused
        }
      }
      hit <- possible[vapply(possible, function(j) {
        all(vapply(cols, function(nm) {
          identical(
            .dmar_fitted_rows(now[[nm]], i),
            .dmar_fitted_rows(original[[nm]], j)
          )
        }, logical(1L)))
      }, logical(1L))]
      if (!length(hit)) .dmar_result_refuse(
        "A fitted row has been edited or repeated."
      )
      idx[i] <- hit[1L]
      unused <- setdiff(unused, idx[i])
    }
  }
  if (anyNA(idx) || anyDuplicated(idx) ||
    !all(vapply(cols, function(nm) {
      identical(now[[nm]], .dmar_fitted_rows(original[[nm]], idx))
    }, logical(1L)))) {
    .dmar_result_refuse("A fitted value or its identifying key has changed.")
  }
  terms <- original[["term"]]
  if (!is.null(terms) && all(c("ci_lower", "ci_upper") %in% terms)) {
    estimand <- record[["estimand"]]
    if (is.null(estimand)) estimand <- record[["facts"]][["ci_estimate"]]
    if (is.null(estimand)) {
      candidates <- setdiff(terms, c(
        "ci_lower", "ci_upper",
        "actual_coverage", "achieved_coverage"
      ))
      if (length(candidates)) estimand <- candidates[[1L]]
    }
    required <- c(
      "ci_lower", estimand, "ci_upper",
      intersect(c("excluded_lower", "excluded_upper"), terms)
    )
    if (!all(required %in% now[["term"]])) {
      .dmar_result_refuse(
        "The estimate or a required confidence-set endpoint is missing."
      )
    }
  }
  x
}


# A tidy long table still combines different rows to report one interval.
# Preserve its fitted origin and a reference for the quantities in this view.
.dmar_record_tidy <- function(table, fit) {
  facts <- .dmar_result_facts(table)
  id <- attr(fit, "original_result", exact = TRUE)[["id"]]
  cols <- sort(setdiff(names(table), "result_id"), method = "radix")
  original <- .dmar_result_columns(table, cols)
  record <- list(
    columns = original, facts = facts, id = id,
    estimand = attr(fit, "ci_estimate", exact = TRUE)
  )
  attr(table, "original_result") <- record
  table[["result_id"]] <- rep.int(id, nrow(table))
  class(table) <- unique(c("dmar_tidy_result", class(table)))
  table
}

# A stacked tidy view can contain multiple results. Keep the references to
# their original rows so a complete selection can be verified after stacking.
#' @export
# nolint start: object_name_linter.
rbind.dmar_tidy_result <- function(..., deparse.level = 1) {
  # nolint end
  args <- list(...)
  registry <- list()
  for (table in args[vapply(args, is.data.frame, logical(1L))]) {
    records <- attr(table[["result_id", exact = TRUE]], "original_results",
      exact = TRUE
    )
    if (is.null(records)) {
      record <- attr(table, "original_result", exact = TRUE)
      if (!is.null(record)) {
        if (!is.list(record) || !is.character(record[["id"]]) ||
              length(record[["id"]]) != 1L || is.na(record[["id"]])) {
          .dmar_result_refuse("The original record is invalid.")
        }
        records <- stats::setNames(list(record), record[["id"]])
      }
    }
    for (id in names(records)) {
      if (!is.null(registry[[id]]) && !identical(registry[[id]], records[[
        id
      ]])) {
        .dmar_result_refuse(
          "Conflicting original records share a result identifier."
        )
      }
      registry[[id]] <- records[[id]]
    }
  }
  out <- rbind.data.frame(..., deparse.level = deparse.level)
  out <- as.data.frame.dmar_tbl(out)
  out[["result_id"]] <- structure(as.character(out[["result_id"]]),
    original_results = registry, class = "dmar_result_id"
  )
  out
}

# Base subset() drops data-frame attributes on column selection. Keep the
# references with the character identifiers so complete selections remain
# verifiable after subsetting, reordering, and serialization.
#' @export
`[.dmar_result_id` <- function(x, i, ...) {
  out <- NextMethod("[")
  records <- attr(x, "original_results", exact = TRUE)
  keep <- intersect(as.character(out), names(records))
  structure(out, original_results = records[keep], class = "dmar_result_id")
}

# [.data.frame drops custom attributes when an explicit column selection is
# supplied, including the implicit all-column selection made by subset().
# Preserve fitted metadata on a view that retains the full set of columns.
#' @export
`[.dmar_tbl` <- function(x, i, j, drop) {
  out <- NextMethod("[")
  if (is.data.frame(out) && all(names(x) %in% names(out))) {
    facts <- setdiff(names(attributes(x)), c("names", "row.names", "class"))
    for (nm in facts) attr(out, nm) <- attr(x, nm, exact = TRUE)
  }
  out
}

#' @export
`[.dmar_tidy_result` <- `[.dmar_tbl`

# A printed comparison may contain complete intervals from more than one
# fit. Validate each interval before letting the usual data-frame printer
# show its individual rows and their result identifiers.
.dmar_verify_tidy_display <- function(x) {
  .dmar_refuse_borrowed_record(x, x[["result_id", exact = TRUE]])
  ids <- unique(x[["result_id", exact = TRUE]])
  if (length(ids) < 2L || anyNA(ids)) {
    .dmar_verified_result(x)
  } else {
    for (id in ids) {
      block <- .dmar_verified_result(x[x[["result_id"]] == id, , drop = FALSE])
      original <- attr(block, "original_result", exact = TRUE)[["columns"]][[
        "term"
      ]]
      terms <- block[["term", exact = TRUE]]
      for (prefix in original[paste0(original, "_ci_lower") %in% original &
                                paste0(original, "_ci_upper") %in% original]) {
        members <- paste0(prefix, c("", "_ci_lower", "_ci_upper"))
        if (any(members %in% terms) && !all(members %in% terms)) {
          .dmar_result_refuse(
            "The estimate or a required confidence-set endpoint is missing."
          )
        }
      }
    }
  }
  invisible(x)
}

#' @export
format.dmar_tidy_result <- function(x, ...) {
  .dmar_verify_tidy_display(x)
  NextMethod("format")
}

#' @export
print.dmar_tidy_result <- function(x, ...) {
  .dmar_verify_tidy_display(x)
  NextMethod("print")
}
