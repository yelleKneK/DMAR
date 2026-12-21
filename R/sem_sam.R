#' Structural Relations Estimated After the Measurement Models
#'
#' Fits local structural-after-measurement (SAM) models using
#' \code{lavaan::sam()}. Each measurement block is estimated separately,
#' and the structural relations use a covariance matrix corrected for
#' measurement error. Two-step standard errors account for estimating the
#' measurement parameters. This offers an alternative to treating estimated
#' factor scores as perfectly measured observations. A latent SEM remains
#' available when this wrapper's narrower scope does not fit the study.
#'
#' @param model A single-group lavaan model string with at least two
#'   simple-structure factors, at least three distinct continuous indicators
#'   per first-order factor, and structural regressions or covariances. A
#'   second-order factor may have at least three separate first-order factors
#'   as indicators. Structural paths may involve those second-order factors,
#'   stand-alone factors and distinct observed criteria or covariates.
#'   Indicators cannot cross-load. Derived parameters, equality constraints,
#'   indicator residual covariances, feedback paths, and latent
#'   interactions are outside this interface's validated scope.
#' @param data Raw numeric observations on all model variables.
#'   The default requires complete observations. The optional FIML method
#'   uses every record with an observed indicator.
#'   An indicator of \code{model} that \code{data} lacks is refused with an
#'   error of class \code{dmar_items_invalid} (see
#'   \code{\link{dmar_metadata}}), as are columns of \code{data} that
#'   share a name.
#' @param estimator \code{"ML"} (default) with normal-theory
#'   \code{"twostep"} errors, or \code{"MLR"} with
#'   \code{"twostep.robust"} errors. Both use local ML mapping and the
#'   ML measurement estimators; the covariance assumptions for inference
#'   differ. Numerical optimization versus an analytic solution does not
#'   determine which SE is appropriate.
#' @param conf_level Nominal confidence level, default 0.95.
#'   A numeric level must be greater than 0 and less than 1.
#' @param gamma_unbiased Logical, default \code{TRUE}. For robust inference,
#'   use lavaan's finite-sample unbiased moment-covariance correction.
#'   \code{FALSE} uses the empirical moment covariance (HC0 convention).
#'
#' @param missing Missing-data method, \code{"complete"} (default) or
#'   \code{"fiml"}. FIML is available under normal-theory ML for two
#'   or three disjoint first-order measurement blocks, with one latent
#'   outcome regressed on the remaining one or two factors.
#'   It requires observations linking the blocks. Observed structural
#'   variables, higher-order blocks and robust standard errors require the
#'   complete-data method.
#'
#' @details
#' This interface supports unweighted, single-level continuous data. It
#' verifies the actual local mapping and two-step SE
#' method after fitting and refuses a substitution. These restrictions
#' distinguish numerical agreement with independent complete-data oracles
#' from evidence for other models or missing-data uncertainty calculations.
#' Small or moderate samples can benefit from separating measurement and
#' structural estimation (Rosseel & Loh, 2024), but SAM does not repair a
#' misspecified or unidentified measurement model.
#'
#' A second-order measurement block with disjoint first-order indicator
#' sets uses local SAM. For an orthogonal bifactor (general and specific
#' factors on the same items), specify global SAM explicitly in
#' \code{lavaan::sam()}. In lavaan 0.7-3 the option
#' \code{orthogonal = TRUE} can switch local SAM to global SAM. Writing
#' zero covariances in model syntax can leave the selected method local.
#' This interface detects overlapping items before fitting.
#'
#' Under FIML the separate measurement blocks and the covariance
#' calculations for local SAM use the available data. Valid inference
#' requires the likelihood and the missing-at-random assumptions to be
#' appropriate for the fitted blocks. The returned counts distinguish any
#' information in a block from a record complete on that block. A case
#' observed on only one block supplies no observed cross-block product.
#' At N = 300 with two four-item blocks, whole-block and item-level
#' missingness, and 200 simulated data sets per mechanism, nominal 95%
#' slope intervals covered 94.5% under MCAR and 94.0% under MAR for the
#' stronger measurement design. With six-fold larger item error variances,
#' coverage fell to 86.0% and 89.5% (Monte Carlo SE 2.5 and 2.2 percentage
#' points). In a three-block design with 128 studies per condition, two
#' predictors correlated .30, three weak indicators per factor (loadings .45
#' to .525), and within-block MAR at N = 200, 105 intervals were returned
#' and 94 covered the true path of .35. The corresponding counts under MCAR
#' were 113 and 102. These rates depend on the design and measurement.
#'
#' Observed structural variables are random variables analyzed in their
#' original units. Each enters through an identity measurement equation
#' with unit loading and zero error variance. This passes its sampling
#' covariance with the other variables to both estimation stages. The
#' representation adds no free measurement parameters and the returned
#' parameter table omits the internal identity equations.
#'
#' Returned intervals concern individual, original-unit parameters.
#' The underlying fit's joint covariance matrix does not populate every
#' cross-stage covariance. Consequently this function refuses user-defined
#' parameters and does not report standardized structural intervals or
#' intervals for effects combining measurement and structural estimates.
#' The attached fit is retained for inspection with that limitation, not as
#' a complete covariance matrix for arbitrary delta-method calculations.
#'
#' @return A \code{\link{dmar_tbl}} with parameter labels, \code{estimate},
#'   \code{se}, \code{statistic}, \code{p_value}, confidence limits,
#'   \code{conf_level}, and \code{stage}. Attributes retain the
#'   \code{fit}, requested and actual \code{method}, and the covariance
#'   limitation. \code{tidy()} retains the rows and \code{glance()} gives
#'   the method and sample size. For FIML, \code{sample_counts} gives
#'   supplied, informative, complete and empty records and the number with
#'   observations in every block. For two blocks the original
#'   \code{both_blocks} count is retained. The
#'   \code{block_counts} gives observed and complete counts per block,
#'   and \code{rows_used} identifies the informative input rows.
#' @template fitted_table_identity
#' @references
#' Rosseel, Y., & Loh, W. W. (2024). A structural after measurement (SAM)
#'   approach to structural equation modeling. \emph{Psychological
#'   Methods, 29}(3), 561--588. \doi{10.1037/met0000503}
#' @author Ken Kelley \email{kkelley@@nd.edu}
#' @examples
#' model <- base::paste0(
#'   "visual =~ t1_visual_perception + t2_cubes + t4_lozenges\n",
#'   "          verbal =~ t6_paragraph_comprehension + t7_sentence ",
#'   "+ t9_word_meaning\n",
#'   "          verbal ~ visual"
#' )
#' sem_sam(model, holzinger_swineford)
#' @family multivariate and latent variable methods
#'
#' @export
sem_sam <- function(model, data, estimator = "ML", conf_level = 0.95,
                    gamma_unbiased = TRUE, missing = "complete") {
  qualify <- .dmar_notes()
  if (!missing(estimator)) {
    .dmar_check_method(estimator, "estimator")
  }
  .fa_require_lavaan()
  .fa_level(conf_level)
  estimator <- match.arg(estimator, c("ML", "MLR"))
  .dmar_check_method(missing, "missing")
  missing <- match.arg(missing, c("complete", "fiml"))
  if (!is.logical(gamma_unbiased) || length(gamma_unbiased) != 1L ||
        is.na(gamma_unbiased)) {
    .dmar_refuse_argument(
      "'gamma_unbiased' must be TRUE or FALSE.",
      arg = "gamma_unbiased"
    )
  }
  if (!is.character(model) || length(model) != 1L || is.na(model) || !nzchar(
    model
  )) {
    .dmar_refuse_argument(
      "'model' must be one lavaan model string.",
      arg = "model"
    )
  }
  pt <- lavaan::lavaanify(model)
  bad <- !pt[["op"]] %in% c("=~", "~", "~~", "~1") |
    grepl(":|\\|", pt[["lhs"]]) | grepl(":|\\|", pt[["rhs"]])
  if (any(bad) || any(pt[["group"]] > 1L) || any(pt[["block"]] > 1L)) {
    .dmar_refuse_argument(c(
      "This local SAM interface supports one continuous group without ",
      "constraints, derived parameters, or interactions."
    ), arg = NULL)
  }
  mm <- pt[pt[["op"]] == "=~", , drop = FALSE]
  factors <- unique(mm[["lhs"]])
  members <- mm[["rhs"]]
  nested <- intersect(members, factors)
  second_order <- unique(mm$lhs[mm$rhs %in% nested])
  indicators <- setdiff(members, nested)
  if (anyDuplicated(members)) {
    .dmar_refuse_argument(c(
      "The measurement blocks have overlapping indicators. For an ",
      "orthogonal bifactor model specify global SAM explicitly with ",
      "lavaan::sam(..., sam_method = 'global')."
    ), arg = "model")
  }
  if (any(second_order %in% nested) ||
        any(mm$rhs[mm$lhs %in% second_order] %in% indicators)) {
    .dmar_refuse_argument(c(
      "Each second-order block must measure distinct first-order factors ",
      "and each first-order block must measure observed items."
    ), arg = "model")
  }
  if (length(factors) < 2L || any(table(mm[["lhs"]]) < 3L)) {
    .dmar_refuse_argument(
      c(
        "Local SAM requires at least two simple-structure factors with ",
        "at least three distinct indicators each and no cross-loadings."
      ),
      arg = NULL
    )
  }
  paths <- pt[pt[["op"]] == "~", , drop = FALSE]
  covs <- pt[pt$op == "~~" & pt$lhs != pt$rhs, , drop = FALSE]
  structural_nodes <- unique(c(paths$lhs, paths$rhs, covs$lhs, covs$rhs))
  if (any(structural_nodes %in% nested)) {
    .dmar_refuse_argument(c(
      "Specify structural paths between whole measurement blocks. A ",
      "first-order facet of a second-order block is a measurement indicator."
    ), arg = "model")
  }
  nodes <- unique(c(factors, structural_nodes))
  if ((!nrow(paths) && !nrow(covs)) || any(nodes %in% indicators)) {
    .dmar_refuse_argument(c(
      "Observed covariates and criteria must be distinct from the measurement ",
      "indicators. Indicator residual covariances and paths involving ",
      "indicators are outside local SAM. Supply structural paths or ",
      "covariances between the structural variables."
    ), arg = "model")
  }
  external <- setdiff(nodes, factors)
  # Include the observed structural variables in the cycle check.
  reach <- matrix(FALSE, length(nodes), length(nodes))
  reach[cbind(match(paths$rhs, nodes), match(paths$lhs, nodes))] <- TRUE
  for (k in seq_along(nodes)) {
    reach <- reach | outer(reach[, k], reach[k, ], "&")
  }
  if (any(diag(reach))) {
    .dmar_refuse_argument(
      "Feedback paths are outside this local SAM interface's scope.",
      arg = NULL
    )
  }
  labelled <- pt[["label"]][nzchar(pt[["label"]])]
  if (anyDuplicated(labelled)) {
    .dmar_refuse_argument(c(
      "Repeated parameter labels impose constraints outside this local ",
      "SAM interface's scope."
    ), arg = NULL)
  }
  # An indicator the data lack is named here, before .fa_data(), whose
  # message speaks of an 'items' argument this function does not have;
  # the class and reason are the ones .fa_data() gives it
  # (dmar_items_invalid, "unknown"; .fa_items_absent()). The names are
  # read as .fa_data() reads them, from the data frame the input becomes.
  if (is.data.frame(data) || is.matrix(data)) {
    absent <- setdiff(c(indicators, external), names(as.data.frame(data)))
    if (length(absent)) {
      .fa_items_absent(c(
        if (all(absent %in% indicators)) "Indicators not found in 'data': " else
          "Structural variables missing from 'data': ",
        paste(absent, collapse = ", "), "."
      ), absent)
    }
  }
  data <- .fa_data(data, c(indicators, external), note = qualify)
  fiml <- missing == "fiml"
  if (!fiml && anyNA(data)) {
    .dmar_refuse_argument(c(
      "The default local SAM requires complete model data. No cases were ",
      "deleted. For an eligible two- or three-block latent regression, ",
      "specify missing = 'fiml'."
    ), arg = "missing")
  }
  outcome <- unique(paths$lhs)
  predictors <- unique(paths$rhs)
  regression <- length(outcome) == 1L && length(factors) %in% 2:3 &&
    setequal(predictors, setdiff(factors, outcome)) &&
    nrow(paths) == length(predictors)
  eligible <- estimator == "ML" && regression && !length(nested) &&
    !length(external) && !nrow(covs) && !any(pt$op == "~1" & pt$user == 1L)
  if (fiml && !eligible) {
    .dmar_refuse_argument(c(
      "SAM FIML supports normal-theory ML for two or three first-order ",
      "factor blocks, with one latent outcome regressed on the other ",
      "factors and free indicator intercepts. Observed structural variables ",
      "require complete data."
    ), arg = "missing")
  }
  mm_args <- list(estimator = estimator, bounds = "none")
  if (fiml) {
    present <- !is.na(as.matrix(data))
    if (any(crossprod(present) == 0L)) {
      .dmar_refuse_argument(c(
        "Every indicator pair must have jointly observed cases for ",
        "the unrestricted FIML covariance."
      ), arg = "data")
    }
    counts <- lapply(factors, function(key) {
      selected <- mm$rhs[mm$lhs == key]
      count <- rowSums(present[, selected, drop = FALSE])
      data.frame(factor = key, observed = sum(count > 0),
                 complete = sum(count == length(selected)))
    })
    blocks <- do.call(rbind, counts)
    rows <- which(rowSums(present) > 0)
    sample <- c(supplied = nrow(data), informative = length(rows),
                complete = sum(stats::complete.cases(data)),
                empty = nrow(data) - length(rows))
    seen <- vapply(factors, function(key) {
      rowSums(present[, mm$rhs[mm$lhs == key], drop = FALSE]) > 0L
    }, logical(nrow(data)))
    in_every_block <- sum(rowSums(seen) == length(factors))
    if (length(factors) == 2L) {
      sample <- c(sample, both_blocks = in_every_block)
    } else {
      sample <- c(sample, all_blocks = in_every_block)
    }
    data <- data[rows, , drop = FALSE]
    mm_args$missing <- "ml"
  }
  identity_items <- character()
  if (length(external)) {
    all_names <- c(names(data), factors)
    generated <- paste0("dmar_observed_", seq_along(external))
    identity_items <- utils::tail(make.unique(c(all_names, generated)),
                                  length(external))
    names(data)[match(external, names(data))] <- identity_items
    equations <- paste0(external, " =~ 1*", identity_items, "\n",
                        identity_items, " ~~ 0*", identity_items)
    model <- paste(c(model, equations), collapse = "\n")
  }
  se <- if (estimator == "ML") "twostep" else "twostep.robust"
  fit <- .lavaan_no_correlation_note(lavaan::sam(model,
    data = data, estimator = estimator,
    missing = if (fiml) "ml" else "listwise", sam_method = "local", se = se,
    gamma.unbiased = gamma_unbiased,
    mm_args = mm_args,
    struc_args = list(estimator = "ML"),
    local_options = list(
      m_method = "ML", lambda_correction = TRUE,
      lambda1_floor = "debias", lambda2_floor = "debias", alpha_correction = 0L
    )
  ))
  actual <- fit@internal
  fiml_changed <- fiml && (!identical(actual$sam.mm.args$missing, "ml") ||
                             !identical(fit@Options$missing, "ml") ||
                             lavaan::lavInspect(fit, "nobs") != length(rows))
  if (
    !identical(actual[["sam.method"]], "local") ||
      !identical(actual[["sam.local.options"]][["m_method"]], "ML") ||
      !identical(fit@Options[["se"]], se) || !identical(fit@vcov[["se"]], se) ||
      !identical(actual[["sam.lavoptions"]][["estimator.orig"]], estimator) ||
      fiml_changed
  ) {
    .dmar_refuse_argument(c(
      "lavaan changed the requested local SAM mapping or uncertainty ",
      "method. No substituted analysis is returned."
    ), arg = NULL)
  }
  if (!isTRUE(lavaan::lavInspect(fit, "converged")) ||
        !isTRUE(lavaan::lavInspect(fit, "post.check")) ||
        any(unlist(actual[["sam_trunc"]]) != 0)) {
    .dmar_refuse_argument(c(
      "The SAM model did not yield an untruncated, proper solution. ",
      "Review the measurement blocks before interpreting structural ",
      "relations."
    ), arg = NULL)
  }
  pe <- lavaan::parameterEstimates(fit,
    level = conf_level, remove_step1 = FALSE
  )
  if (length(identity_items)) {
    pe <- pe[!pe$lhs %in% identity_items & !pe$rhs %in% identity_items, ,
             drop = FALSE]
  }
  out <- .fa_parameter_table(pe, conf_level)
  out$stage <- ifelse(pe[["op"]] == "=~" | pe[["lhs"]] %in% indicators,
    "measurement", "structural"
  )
  if (length(nested)) {
    out$stage <- ifelse(pe$step == 1L, "measurement", "structural")
  }
  free <- !is.na(pe[["se"]]) & pe[["se"]] > 0
  if (!any(free) || any(!is.finite(pe[["se"]]))) {
    .dmar_refuse_argument(
      "Two-step parameter uncertainty is unavailable for this SAM fit.",
      arg = NULL
    )
  }
  limitation <- paste0(
    "Local SAM: ", estimator, "; SE: ", se,
    if (fiml) "; FIML for incomplete data" else "; complete continuous data",
    "; gamma_unbiased = ", gamma_unbiased,
    ". Intervals concern individual original-unit parameters. Cross-stage ",
    "covariance cells are incomplete; do not use the attached fit for ",
    "arbitrary derived or standardized structural intervals."
  )
  if (fiml) {
    limitation <- paste0(limitation, " Weak measurement can reduce slope ",
                         "interval coverage. In an N = 300 simulation, ",
                         "nominal 95% intervals covered 86% under MCAR ",
                         "and 89.5% under MAR.")
  }
  attr(out, "fit") <- fit
  attr(out, "method") <- list(
    N = nrow(data), estimator = estimator,
    se = se, missing = if (fiml) "fiml" else "complete data",
    sam_method = actual[["sam.method"]],
    mapping = actual[["sam.local.options"]][["m_method"]], gamma_unbiased =
      gamma_unbiased,
    measurement_args = actual[["sam.mm.args"]], structural_args = actual[[
      "sam.struc.args"
    ]]
  )
  if (fiml) {
    attr(out, "sample_counts") <- sample
    attr(out, "block_counts") <- blocks
    attr(out, "rows_used") <- rows
  }
  if (length(second_order)) {
    attr(out, "method")$second_order_factors <- second_order
  }
  if (length(external)) attr(out, "method")$observed_structural <- external
  attr(out, "analysis_note") <- limitation
  result <- .as_dmar_tbl(out,
    conf_level = conf_level, p_terms = "p_value",
    subclass = "dmar_factor_analysis"
  )
  .dmar_add_notes(result, qualify())
}
