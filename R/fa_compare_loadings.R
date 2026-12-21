.compare_loading_covariance <- function(data) {
  covariance <- stats::cov(data)
  variance <- diag(covariance)
  if (any(!is.finite(covariance))) {
    return(list(
      status = "nonfinite_covariance",
      detail = "Nonfinite sample covariance."
    ))
  }
  if (any(variance <= 0)) {
    return(list(
      status = "constant_item",
      detail = paste(names(variance)[variance <= 0], collapse = ", ")
    ))
  }
  # Work on the correlation scale so the rank check is insensitive to units.
  correlation <- stats::cov2cor(covariance)
  least <- min(eigen(correlation, symmetric = TRUE, only.values = TRUE)$values)
  if (least <= ncol(data)*.Machine$double.eps) {
    return(list(
      status = "singular_covariance",
      detail = "Selected items have a singular or indefinite sample covariance."
    ))
  }
  list(status = "ok", detail = "")
}

.compare_loading_inputs <- function(data, factors, min_factors = 2L,
                                    fiml = FALSE) {
  if (!is.data.frame(data) || anyDuplicated(names(data))) {
    .dmar_refuse_argument(
      "'data' must be a data frame with unique column names.",
      arg = "data"
    )
  }
  keys <- names(factors)
  if (!is.list(factors) || is.data.frame(factors) || length(
    factors
  ) < min_factors ||
    is.null(keys) || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(
    keys
  )) {
    .dmar_refuse_argument(
      sprintf(
        "Supply at least %d uniquely named factor(s).", min_factors
      ),
      arg = "factors"
    )
  }
  valid_block <- function(x) {
    is.character(x) && is.null(dim(x)) && length(x) >= 3L &&
      !anyNA(x) && all(nzchar(x))
  }
  if (!all(vapply(factors, valid_block, logical(1)))) {
    .dmar_refuse_argument("Each factor must specify at least three item names.",
      arg = "factors"
    )
  }
  items <- unlist(factors, use.names = FALSE)
  if (anyDuplicated(items) || length(intersect(keys, items))) {
    .dmar_refuse_argument(
      "Use disjoint item sets and distinct factor and item names.",
      arg = "factors"
    )
  }
  # Both engines receive formula text written from these names.
  label <- c(keys, items)
  if (any(make.names(label) != label) ||
        any(!grepl("^[A-Za-z.][A-Za-z0-9._]*$", label))) {
    .dmar_refuse_argument(
      "Factor and item names must be simple, syntactic R names.",
      arg = "factors"
    )
  }
  absent <- setdiff(items, names(data))
  if (length(absent)) {
    .dmar_refuse_argument(paste0("Missing item columns: ", paste(absent,
                            collapse = ", "
                          )), arg = "factors")
  }
  selected <- as.data.frame(data)[items]
  continuous <- function(x) {
    is.numeric(x) && !is.object(x) && is.null(dim(x)) && !is.complex(x)
  }
  if (!all(vapply(selected, continuous, logical(1)))) {
    .dmar_refuse_argument(
      "Selected items must be ordinary continuous numeric columns.",
      arg = "data"
    )
  }
  if (any(vapply(selected, function(x) any(is.infinite(x)), logical(1)))) {
    .dmar_refuse_argument("Selected items contain infinite values.",
      arg = "data"
    )
  }
  if (fiml) {
    observed <- !is.na(as.matrix(selected))
    if (any(crossprod(observed) < 2L)) {
      .dmar_refuse_argument(
        "Each item pair needs jointly observed cases for this FIML comparison.",
        arg = "data"
      )
    }
    rows <- which(rowSums(observed) > 0L)
    return(list(data = selected[rows, , drop = FALSE], rows = rows,
                items = items))
  }
  rows <- which(stats::complete.cases(selected))
  used <- selected[rows, , drop = FALSE]
  if (nrow(used) <= ncol(used)) {
    .dmar_refuse_argument(
      "Common complete cases must outnumber the selected items for ML.",
      arg = "data"
    )
  }
  covariance <- .compare_loading_covariance(used)
  if (covariance$status != "ok") {
    .dmar_refuse_argument(paste0(
      "The common complete-case covariance must be positive definite.",
      " ", covariance$detail
    ), arg = "data")
  }
  list(data = used, rows = rows, items = items)
}

.compare_loading_extract <- function(fit, blocks) {
  failure <- function(status, detail) list(status = status, detail = detail)
  if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
    return(failure("not_converged", "The optimizer did not converge."))
  }
  est <- lavaan::lavInspect(fit, "est")
  # A structural fit can represent observed outcomes with zero measurement
  # error. Check the residuals of the requested indicators here.
  errors <- diag(est$theta)[unlist(blocks, use.names = FALSE)]
  if (any(!is.finite(errors)) || any(errors <= 0)) {
    bad <- names(errors)[!is.finite(errors) | errors <= 0]
    return(failure("improper_residual", paste(bad, collapse = ", ")))
  }
  phi <- est$psi
  if (any(!is.finite(phi)) ||
        min(eigen(phi, symmetric = TRUE, only.values = TRUE)$values) <=
          .Machine$double.eps*nrow(phi)*max(abs(phi))) {
    return(failure(
      "latent_covariance",
      "The latent covariance is singular or indefinite."
    ))
  }
  delta <- lavaan::lavInspect(fit, "delta")
  if (any(!is.finite(delta)) || qr(delta)$rank < ncol(delta)) {
    return(failure(
      "rank_deficient",
      "The model Jacobian lacks full column rank."
    ))
  }
  lambda <- lavaan::lavInspect(fit, "std")$lambda
  loadings <- numeric(0)
  direction <- stats::setNames(numeric(length(blocks)), names(blocks))
  for (key in names(blocks)) {
    values <- lambda[blocks[[key]], key]
    if (any(!is.finite(values))) {
      return(failure("nonfinite_loading", key))
    }
    if (abs(values[1L]) <= sqrt(.Machine$double.eps)) {
      return(failure("ambiguous_orientation", paste(key, blocks[[key]][1L])))
    }
    direction[key] <- sign(values[1L])
    loadings <- c(loadings, unname(direction[key]*values))
  }
  list(status = "ok", detail = "", loadings = loadings, direction = direction)
}

.compare_block_coefficients <- function(fit, blocks, direction) {
  est <- lavaan::lavInspect(fit, "est")
  coefficients <- vapply(names(blocks), function(key) {
    items <- blocks[[key]]
    # Per-factor definitions from fa_confirmatory(). Raw loadings preserve
    # the unit-weighted sum on the supplied item scales. Each model here
    # has diagonal indicator residuals and no cross-loadings.
    lambda <- est$lambda[items, key]*sqrt(est$psi[key, key])
    theta <- diag(est$theta)[items]
    common <- sum(lambda)^2
    q <- sum(lambda^2/theta)
    c(
      omega = common/(common + sum(theta)),
      ave = mean(lambda^2/(lambda^2 + theta)),
      H = q/(1 + q)
    )
  }, numeric(3L))
  pairs <- numeric()
  if (length(blocks) > 1L) {
    keys <- names(blocks)
    phi <- stats::cov2cor(est$psi[keys, keys, drop = FALSE])*tcrossprod(
      direction
    )
    pairs <- phi[t(utils::combn(seq_along(keys), 2L))]
  }
  list(coefficients = as.numeric(coefficients), correlations = as.numeric(
    pairs
  ))
}

.compare_loading_model <- function(data, blocks, syntax, observed,
                                   fiml = FALSE) {
  fit <- NULL
  notes <- new.env(parent = emptyenv())
  notes$messages <- character(0)
  if (!observed && !fiml) {
    covariance <- .compare_loading_covariance(data[unlist(blocks,
                                                use.names = FALSE
                                              )])
    if (covariance$status != "ok") {
      covariance$warnings <- character()
      return(covariance)
    }
  }
  info <- tryCatch(withCallingHandlers(
    {
      if (fiml) {
        items <- unlist(blocks, use.names = FALSE)
        used <- rowSums(!is.na(data[items])) > 0L
        fit <- .lavaan_no_correlation_note(lavaan::cfa(syntax,
          data = data[used, items, drop = FALSE],
          std.lv = TRUE, estimator = "ML", meanstructure = TRUE,
          missing = "ml", se = "none",
          test = if (observed) "standard" else "none", baseline = observed
        ))
        if (!identical(fit@Options$missing, "ml") ||
              lavaan::lavInspect(fit, "nobs") != sum(used)) {
          .dmar_refuse("The fit did not retain the requested FIML cases.",
                       "measurement_fit_failed")
        }
      } else if (observed) {
        fit <- fa_confirmatory(
          data = data, factors = blocks,
          missing = "listwise", estimator = "ML", meanstructure = FALSE,
          se = "none", output = "fit"
        )
      } else {
        # The same free loadings, unit latent variances, diagonal item residuals
        # and freely correlated factors. Resamples need no baseline model or
        # SEs.
        fit <- .lavaan_no_correlation_note(lavaan::cfa(syntax,
          data = data, std.lv = TRUE, estimator = "ML",
          meanstructure = FALSE, missing = "listwise", se = "none",
          test = "none",
          baseline = FALSE
        ))
      }
      info <- .compare_loading_extract(fit, blocks)
      if (info$status == "ok") {
        info <- c(info, .compare_block_coefficients(
          fit, blocks,
          info$direction
        ))
      }
      info
    },
    warning = function(w) {
      notes$messages <- c(notes$messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  ), error = function(e) {
    list(status = "fit_error", detail = conditionMessage(e))
  })
  info$warnings <- unique(notes$messages)
  if (observed) info["fit"] <- list(fit)
  info
}

# Both optional comparisons use the observed complete-case sample and ML.
# A numerical failure leaves the requested statistic unavailable.
.compare_measurement_tests <- function(data, blocks, syntax, joint, direction,
                                       compare_efa, correlation_cut) {
  rows <- list()
  keys <- names(blocks)
  k <- length(keys)
  # Record other numerical warnings in the row for the fit that raised them.
  evaluate <- function(f) {
    notes <- .dmar_notes()
    value <- tryCatch(withCallingHandlers(f(), warning = function(w) {
      notes(conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
    if (inherits(value, "error")) {
      return(list(
        chisq = NA_real_, status = "unavailable",
        detail = paste(c(notes(), conditionMessage(value)),
          collapse = " "
        )
      ))
    }
    list(chisq = unname(value), status = "ok", detail = paste(notes(),
      collapse = " "
    ))
  }
  row <- function(test, df, result, lhs = NA_character_, rhs = NA_character_,
                  estimate = NA_real_, cut = NA_real_) {
    statistic <- result$chisq
    if (is.finite(statistic) && statistic < -1e-5) {
      result$status <- "likelihood_reversal"
      result$detail <- "The restricted fit had a higher likelihood."
      statistic <- NA_real_
    }
    statistic <- max(0, statistic)
    data.frame(
      test = test, factor_1 = lhs, factor_2 = rhs,
      correlation = unname(estimate), cut = cut, chisq = statistic,
      df = as.integer(df),
      p_value = stats::pchisq(statistic, df, lower.tail = FALSE),
      status = result$status, detail = result$detail
    )
  }
  failed <- list(
    chisq = NA_real_, status = "joint_fit_failed",
    detail = "The joint measurement model lacks an admissible fit."
  )
  # More general EFA permits cross-loadings but the same number of factors.
  if (compare_efa) {
    df <- (k - 1L)*(ncol(data) - k)
    result <- if (joint$status != "ok") failed else evaluate(function() {
      efa <- fa_exploratory(
        data = data, nfactors = k, rotation = "none",
        estimator = "ML", missing = "listwise",
        point_estimates_only = TRUE
      )
      ref <- attr(efa, "fit")
      observed <- lavaan::fitMeasures(joint$fit, c("chisq", "df"))
      unrestricted <- lavaan::fitMeasures(ref, c("chisq", "df"))
      if (!isTRUE(observed[["df"]] - unrestricted[["df"]] == df)) {
        .dmar_refuse(
          base::paste0(
            "Fitted degrees of freedom differed from the simple-structure ",
            "contrast."
          ), "computation_failed"
        )
      }
      observed[["chisq"]] - unrestricted[["chisq"]]
    })
    rows[[1L]] <- row("cfa_vs_efa", df, result)
  }
  if (!is.null(correlation_cut)) {
    pairs <- utils::combn(keys, 2L, simplify = FALSE)
    phi <- if (joint$status == "ok") lavaan::lavInspect(joint$fit, "cor.lv")
    for (pair in pairs) {
      lhs <- pair[1L]
      rhs <- pair[2L]
      rho <- if (is.null(phi)) NA_real_ else phi[lhs, rhs]*direction[
        lhs
      ]*direction[rhs]
      result <- if (is.na(rho)) {
        failed
      } else if (abs(rho) >= correlation_cut) {
        list(chisq = 0, status = "at_or_above_cut", detail = "")
      } else if (correlation_cut == 1 && k > 2L) {
        # A unit pair must have matching correlations (up to sign) with
        # every other factor. Freeing those correlations independently
        # allows an indefinite latent covariance. Merging factors tests
        # additional restrictions and is a different comparison.
        list(
          chisq = NA_real_, status = "singular_multifactor_null",
          detail = base::paste0(
            "Perfect correlation also constrains relationships to the ",
            "other factors."
          )
        )
      } else {
        evaluate(function() {
          if (correlation_cut == 1) {
            # With two factors the legitimate unit-correlation null is
            # the one-factor model on their combined indicators.
            null_syntax <- paste(lhs, "=~", paste(unlist(blocks),
              collapse = " + "
            ))
          } else {
            native_cut <- if (phi[lhs, rhs] < 0) -correlation_cut else
              correlation_cut
            null_syntax <- paste(syntax, sprintf(
              "%s ~~ %.17g*%s", lhs,
              native_cut, rhs
            ),
            sep = "\n"
            )
          }
          ref <- .lavaan_no_correlation_note(lavaan::cfa(null_syntax,
            data = data, std.lv = TRUE,
            estimator = "ML",
            meanstructure = FALSE, missing = "listwise", se = "none",
            baseline = FALSE
          ))
          ref_blocks <- if (correlation_cut == 1) {
            stats::setNames(list(unlist(blocks, use.names = FALSE)), lhs)
          } else {
            blocks
          }
          check <- .compare_loading_extract(ref, ref_blocks)
          if (check$status != "ok") {
            .dmar_refuse(paste(check$status, check$detail),
                         "measurement_fit_failed")
          }
          null <- lavaan::fitMeasures(ref, c("df", "chisq"))
          free <- lavaan::fitMeasures(joint$fit, c("df", "chisq"))
          if (!isTRUE(null[["df"]] - free[["df"]] == 1)) {
            .dmar_refuse(
              "The fitted models did not differ by one degree of freedom.",
              "computation_failed"
            )
          }
          null[["chisq"]] - free[["chisq"]]
        })
      }
      rows[[length(rows) + 1L]] <- row(
        "correlation_cut", 1L, result, lhs, rhs,
        rho, correlation_cut
      )
    }
  }
  do.call(rbind, rows)
}

#' Compare Standardized Loadings Across Standalone and Joint Factor Models
#'
#' Fit each construct on its own and all constructs together, allowing the
#' factors to correlate. Report the change in each fully standardized loading
#' from its standalone fit to its joint fit, the measurement coefficients for
#' each construct, and the associations between constructs.
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param data Data frame of independent cases with continuous numeric items.
#'   Other columns have no bearing on the sample.
#' @param missing Use \code{"complete"} for the common complete cases or
#'   \code{"fiml"} for observed-data normal maximum likelihood with free
#'   intercepts. Each FIML fit retains cases observed on any of its items.
#'   Each bootstrap draw resamples all supplied people with their response
#'   patterns, including empty records. Inference uses draws in which all
#'   models have an admissible fit. Each block must itself satisfy
#'   ignorable missingness. A response depending on a variable omitted
#'   from a standalone block can
#'   invalidate its comparison with the joint fit. Under FIML, HTMT and
#'   the optional restriction tests are unavailable.
#' @param factors Named list of at least two disjoint sets of at least three
#'   item names. Factor and item names must be distinct, syntactic R names.
#'   The first item in each set fixes its factor's positive orientation.
#' @param ci_method Use \code{"none"} for estimates or \code{"percentile"} for
#'   pointwise paired case-bootstrap intervals for the loadings, their
#'   differences, the reliability and AVE estimates, and factor correlations.
#' @param B Number of attempted bootstrap resamples. Default 1000.
#' @param conf_level Nominal confidence level. Default 0.95.
#' @param seed Optional whole-number seed. A supplied seed preserves the
#'   caller's random number stream.
#' @param progress Optional callback accepting attempted and requested counts.
#'   Returning \code{FALSE} raises \code{dmar_bootstrap_cancelled}.
#' @param compare_efa Logical. If TRUE, compare the joint model with ML
#'   EFA of the same factor count on the same observations.
#' @param correlation_cut Optional positive absolute correlation bound at
#'   most one. Test each factor pair against this specified magnitude.
#' @details Each fit uses maximum likelihood and diagonal item residuals.
#'   The joint model fixes cross-loadings to zero. An admissible three-item
#'   standalone model has zero degrees of freedom. Its fit cannot test the
#'   one-factor restriction. The changes describe sensitivity to model
#'   specification. A change alone cannot diagnose its cause.
#'
#'   Each draw fits all models to one resample. Only draws with admissible
#'   solutions in every fit enter the percentiles. These approximate,
#'   pointwise intervals can have poor coverage when the data are sparse
#'   or many solutions are inadmissible. When many draws are inadmissible,
#'   the percentiles describe only the resamples with admissible fits, not
#'   the whole sampling distribution. When more than half are inadmissible,
#'   no interval is reported. Under weak measurement this can happen in a
#'   large share of studies. See \code{\link{dmar_bootstrap}}.
#' Omega uses the model-implied variance of the unit-weighted sum on the
#' original item scales. AVE is the mean squared standardized loading.
#' Hancock and Mueller's H weights indicators for maximal reliability.
#' The Fornell--Larcker comparison is made separately for each construct
#' against the squared joint factor correlation. The HTMT statistic uses
#' absolute observed item correlations on the same complete cases.
#' The optional CFA-versus-EFA likelihood-ratio test assesses simple
#' structure among models with the same number of factors. For the optional
#' chi-square(cut) procedure of \enc{Rönkkö}{Ronkko} and Cho (2022), a magnitude
#' already
#' at or above the supplied cut gives statistic zero. Otherwise, the focal
#' covariance of unit-variance factors is fixed at the signed bound.
#' Each pair receives the ordinary one-df chi-square reference used by the
#' authors, without multiplicity adjustment. At the unit boundary this
#' is a conservative reference for a one-sided claim. A cut of one tests a
#' single
#' common factor for two constructs. With additional factors that null
#' also constrains correlations to the other constructs, so the single-pair
#' test is unavailable. A failed or inadmissible optional fit is recorded.
#' @return A list with item-level \code{loadings} (standalone and joint
#'   standardized loadings, their difference and interval limits),
#'   \code{model_fit} (fit, sample size, degrees of freedom and status for
#'   each model), \code{coefficients} (omega, AVE and H by model and factor),
#'   \code{discriminant} (oriented joint correlations, interval limits,
#'   HTMT and the two AVE comparisons), and \code{fits} (the fitted lavaan
#'   objects). The remaining
#'   components give original \code{rows_used}, the \code{sample} summary
#'   (including \code{rows_by_fit} under FIML),
#'   the \code{orientation} mapping, \code{settings}, and \code{bootstrap}
#'   counts, failure reasons, and interval qualifications. Optional
#'   likelihood-ratio
#'   tests appear in \code{restriction_tests}, one row per comparison.
#' @references
#' Fornell, C., & Larcker, D. F. (1981). Evaluating structural equation models
#' with unobservable variables and measurement error. \emph{Journal of
#' Marketing Research, 18}(1), 39--50.
#' \doi{10.1177/002224378101800104}
#'
#' Hancock, G. R., & Mueller, R. O. (2001). Rethinking construct reliability
#' within latent variable systems. In R. Cudeck, S. du Toit, & D.
#' \enc{Sörbom}{Sorbom} (Eds.), \emph{Structural equation modeling:
#' Present and future} (pp. 195--216). Scientific Software International.
#'
#' Henseler, J., Ringle, C. M., & Sarstedt, M. (2015). A new criterion for
#' assessing discriminant validity in variance-based structural equation
#' modeling. \emph{Journal of the Academy of Marketing Science, 43}, 115--135.
#' \doi{10.1007/s11747-014-0403-8}
#'
#' \enc{Rönkkö}{Ronkko}, M., & Cho, E. (2022). An updated guideline for
#' assessing discriminant validity. \emph{Organizational Research Methods,
#' 25}(1), 6--47. \doi{10.1177/1094428120968614}
#' @seealso \code{\link{fa_confirmatory}}, \code{\link{htmt}},
#'   \code{\link{fa_compare_correlations}},
#'   \code{\link{sem_between_construct_test}}
#' @family multivariate and latent variable methods
#' @examples
#' sets <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6))
#' result <- fa_compare_loadings(lavaan::HolzingerSwineford1939, sets)
#' result$loadings
#' result$coefficients
#' result$discriminant
#' @export
fa_compare_loadings <- function(data, factors,
                                ci_method = c("none", "percentile"),
                                B = 1000L, conf_level = 0.95,
                                seed = NULL, progress = NULL,
                                compare_efa = FALSE, correlation_cut = NULL,
                                missing = "complete") {
  .dmar_check_method(missing, "missing")
  missing <- match.arg(missing, c("complete", "fiml"))
  fiml <- missing == "fiml"
  if (fiml && (isTRUE(compare_efa) || !is.null(correlation_cut))) {
    .dmar_refuse_argument("The restriction tests require complete-case ML.",
                          arg = "missing")
  }
  .dmar_check_flag(compare_efa, "compare_efa")
  if (!is.null(correlation_cut) && (
    !is.numeric(correlation_cut) || !is.null(dim(correlation_cut)) ||
      length(correlation_cut) != 1L || !is.finite(correlation_cut) ||
      correlation_cut <= 0 || correlation_cut > 1
  )) {
    .dmar_refuse_argument("Supply a finite absolute correlation cut in (0, 1].",
      arg = "correlation_cut"
    )
  }
  if (!missing(ci_method)) .dmar_check_method(ci_method, "ci_method")
  ci_method <- match.arg(ci_method)
  .dmar_check_conf_level(conf_level)
  tail_prob <- (1 - conf_level)/2
  required <- .dmar_boot_required("quantile", tail_prob)
  resample <- ci_method == "percentile"
  if (resample) B <- .dmar_check_B(B, tail = tail_prob, conf_level = conf_level)
  progress <- .check_progress(progress)
  .dmar_local_seed(seed)
  input <- .compare_loading_inputs(data, factors, fiml = fiml)
  if (!requireNamespace("lavaan", quietly = TRUE)) {
    .dmar_refuse("Install 'lavaan' to fit the measurement models.",
      "package_required",
      package = "lavaan"
    )
  }
  keys <- names(factors)
  k <- length(keys)
  joint <- k + 1L
  specs <- c(lapply(keys, function(key) factors[key]), list(factors))
  syntax <- vapply(specs, function(blocks) {
    lines <- vapply(names(blocks), function(key) {
      paste(key, "=~", paste(blocks[[key]], collapse = " + "))
    }, character(1))
    paste(lines, collapse = "\n")
  }, character(1))
  observed <- lapply(seq_along(specs), function(i) {
    .compare_loading_model(input$data, specs[[i]], syntax[i], observed = TRUE,
                           fiml = fiml)
  })
  model <- c(rep("alone", k), "joint")
  factor_name <- c(keys, NA_character_)
  model_fit <- data.frame(
    model = model, factor = factor_name,
    N = NA_integer_, df = NA_real_, just_identified = NA,
    chisq = NA_real_, p_value = NA_real_, cfi = NA_real_, rmsea = NA_real_,
    srmr = NA_real_, status = vapply(observed, "[[", character(1), "status"),
    detail = vapply(observed, "[[", character(1), "detail")
  )
  model_fit$warnings <- I(lapply(observed, "[[", "warnings"))
  loadings <- data.frame(
    factor = rep(keys, lengths(factors)),
    item = input$items,
    loading_alone = NA_real_, loading_joint = NA_real_, difference = NA_real_,
    ci_lower = NA_real_, ci_upper = NA_real_
  )
  loadings$loading_alone_ci_lower <- loadings$loading_alone_ci_upper <- NA_real_
  loadings$loading_joint_ci_lower <- loadings$loading_joint_ci_upper <- NA_real_
  coefficients <- do.call(rbind, lapply(seq_along(specs), function(i) {
    number <- length(specs[[i]])
    data.frame(
      model = model[i], factor = rep(names(specs[[i]]), each = 3L),
      term = rep(c("omega", "ave", "H"), number), estimate = NA_real_,
      ci_lower = NA_real_, ci_upper = NA_real_
    )
  }))
  pairs <- utils::combn(keys, 2L)
  ratios <- if (fiml) {
    structure(rep(NA_real_, ncol(pairs)),
              undefined = rep("HTMT unavailable under FIML", ncol(pairs)))
  } else {
    .htmt_from_blocks(input$data, factors)
  }
  discriminant <- data.frame(
    factor_1 = pairs[1L, ], factor_2 = pairs[2L, ],
    correlation = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
    htmt = as.numeric(ratios), htmt_diagnostic = unname(attr(
      ratios,
      "undefined"
    ))
  )
  orientation <- data.frame(
    factor = keys,
    anchor = unname(vapply(factors, "[[", character(1), 1L)),
    sign_alone = NA_real_, sign_joint = NA_real_
  )
  for (i in seq_along(observed)) {
    entry <- observed[[i]]
    if (is.null(entry$fit)) next
    model_fit$N[i] <- lavaan::lavInspect(entry$fit, "nobs")
    measure_names <- c("df", "chisq", "pvalue", "cfi", "rmsea", "srmr")
    measure_note <- new.env(parent = emptyenv())
    measure_note$messages <- character(0)
    measures <- tryCatch(withCallingHandlers(
      lavaan::fitMeasures(entry$fit, measure_names),
      warning = function(w) {
        measure_note$messages <- c(measure_note$messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ), error = function(e) {
      measure_note$messages <- c(measure_note$messages, conditionMessage(e))
      stats::setNames(rep(NA_real_, length(measure_names)), measure_names)
    })
    model_fit$warnings[[i]] <- unique(c(entry$warnings, measure_note$messages))
    model_fit$df[i] <- measures["df"]
    model_fit$just_identified[i] <- measures["df"] == 0 && entry$status == "ok"
    model_fit$chisq[i] <- measures["chisq"]
    if (isTRUE(measures["df"] > 0)) {
      model_fit[i, c("p_value", "cfi", "rmsea", "srmr")] <-
        as.list(unname(measures[c("pvalue", "cfi", "rmsea", "srmr")]))
    }
    if (entry$status != "ok") next
    group <- coefficients$model == model[i] & coefficients$factor %in% names(
      specs[[i]]
    )
    coefficients$estimate[group] <- entry$coefficients
    if (i == joint) {
      discriminant$correlation <- entry$correlations
      loadings$loading_joint <- entry$loadings
      orientation$sign_joint <- unname(entry$direction)
    } else {
      loadings$loading_alone[loadings$factor == keys[i]] <- entry$loadings
      orientation$sign_alone[i] <- unname(entry$direction)
    }
  }
  loadings$difference <- loadings$loading_joint - loadings$loading_alone
  joint_ave <- coefficients[coefficients$model == "joint" & coefficients$term ==
                              "ave", ]
  discriminant$ave_1 <- joint_ave$estimate[match(
    discriminant$factor_1,
    joint_ave$factor
  )]
  discriminant$ave_2 <- joint_ave$estimate[match(
    discriminant$factor_2,
    joint_ave$factor
  )]
  discriminant$shared_variance <- discriminant$correlation^2
  discriminant$ave_1_exceeds_shared <- discriminant$ave_1 >
    discriminant$shared_variance
  discriminant$ave_2_exceeds_shared <- discriminant$ave_2 >
    discriminant$shared_variance
  fits <- lapply(observed, "[[", "fit")
  fits <- list(alone = stats::setNames(fits[seq_len(k)], keys), joint = fits[[
    joint
  ]])
  complete <- all(model_fit$status == "ok")
  failures <- data.frame(
    replicate = integer(), model = character(),
    factor = character(), reason = character(), detail = character()
  )
  warnings_seen <- data.frame(
    replicate = integer(), model = character(),
    factor = character(), message = character()
  )
  bootstrap <- list(
    attempted = 0L, usable = 0L, dropped = 0L,
    requested = if (resample) as.integer(B) else 0L, required = required,
    exploratory = resample && .dmar_boot_exploratory() && B < required,
    status = "not_requested", expected_per_tail = NA_real_,
    low_tail_resolution = NA, tail_caution = FALSE, failures = failures,
    reasons = data.frame(reason = character(), n = integer()),
    warnings = warnings_seen
  )
  if (!complete) {
    if (resample) bootstrap$status <- "point_fit_failed"
    .dmar_warn("One or more observed fits failed. See model_fit.",
      "measurement_fit_failed",
      status = model_fit$status
    )
  } else if (resample) {
    B <- as.integer(B)
    alone_draws <- joint_draws <- matrix(NA_real_, B, nrow(loadings))
    coefficient_draws <- matrix(NA_real_, B, nrow(coefficients))
    correlation_draws <- matrix(NA_real_, B, nrow(discriminant))
    failed <- vector("list", B)
    draw_warnings <- vector("list", B)
    sampling_data <- if (fiml) as.data.frame(data)[input$items] else input$data
    for (b in seq_len(B)) {
      index <- sample.int(nrow(sampling_data), replace = TRUE)
      draw <- sampling_data[index, , drop = FALSE]
      alone_values <- coefficient_values <- numeric(0)
      for (i in seq_along(specs)) {
        entry <- .compare_loading_model(draw, specs[[i]], syntax[i],
          observed = FALSE, fiml = fiml
        )
        if (length(entry$warnings)) {
          draw_warnings[[b]] <- rbind(draw_warnings[[b]], data.frame(
            replicate = b,
            model = model[i], factor = factor_name[i], message = entry$warnings
          ))
        }
        if (entry$status != "ok") {
          failed[[b]] <- data.frame(
            replicate = b, model = model[i],
            factor = factor_name[i], reason = entry$status,
            detail = entry$detail
          )
          break
        }
        coefficient_values <- c(coefficient_values, entry$coefficients)
        if (i == joint) {
          alone_draws[b, ] <- alone_values
          joint_draws[b, ] <- entry$loadings
          coefficient_draws[b, ] <- coefficient_values
          correlation_draws[b, ] <- entry$correlations
        } else {
          alone_values <- c(alone_values, entry$loadings)
        }
      }
      .boot_progress(progress, b, B)
    }
    ok <- stats::complete.cases(joint_draws)
    usable <- sum(ok)
    dropped <- B - usable
    bootstrap$attempted <- B
    bootstrap$usable <- usable
    bootstrap$dropped <- dropped
    bootstrap$status <- if (!dropped) "complete" else "dropped"
    bootstrap$expected_per_tail <- usable*tail_prob
    bootstrap$low_tail_resolution <- bootstrap$expected_per_tail < 10 - 1e-8
    bootstrap$tail_caution <- dropped > 0 && dropped >= B*tail_prob - 1e-8
    if (any(lengths(draw_warnings))) bootstrap$warnings <- do.call(
      rbind,
      draw_warnings
    )
    if (dropped) {
      bootstrap$failures <- do.call(rbind, failed)
      counts <- table(bootstrap$failures$reason)
      bootstrap$reasons <- data.frame(reason = names(counts), n = as.integer(
        counts
      ))
    }
    if (dropped > B/2 || usable < 2L) {
      bootstrap$status <- "insufficient_share"
    } else {
      limits <- function(x) {
        t(vapply(seq_len(ncol(x)), function(j) {
          stats::quantile(x[ok, j],
            probs = c(tail_prob, 1 - tail_prob),
            names = FALSE, type = 7
          )
        }, numeric(2L)))
      }
      loadings[c("ci_lower", "ci_upper")] <- as.data.frame(limits(
        joint_draws - alone_draws
      ))
      loadings[c("loading_alone_ci_lower", "loading_alone_ci_upper")] <-
        as.data.frame(limits(alone_draws))
      loadings[c("loading_joint_ci_lower", "loading_joint_ci_upper")] <-
        as.data.frame(limits(joint_draws))
      coefficients[c("ci_lower", "ci_upper")] <- as.data.frame(limits(
        coefficient_draws
      ))
      discriminant[c("ci_lower", "ci_upper")] <- as.data.frame(limits(
        correlation_draws
      ))
    }
    if (dropped) {
      extra <- if (bootstrap$status == "insufficient_share") {
        " Too few usable draws to report intervals."
      } else if (bootstrap$tail_caution) {
        " The dropped share reaches the probability beyond an interval limit."
      } else {
        ""
      }
      resolution <- if (bootstrap$low_tail_resolution) {
        sprintf(
          " Usable draws give %.3g expected draws per tail (below ten).",
          bootstrap$expected_per_tail
        )
      } else {
        ""
      }
      conditional <- if (bootstrap$status == "dropped") {
        " Reported intervals use the draws for which all fits succeeded."
      } else {
        ""
      }
      .dmar_warn(
        sprintf(
          "%d of %d paired draws failed.%s%s%s See bootstrap$failures.",
          dropped, B, extra, resolution, conditional
        ), "bootstrap_dropped",
        attempted = B, usable = usable, dropped = dropped
      )
    }
  }
  restriction_tests <- NULL
  if (compare_efa || !is.null(correlation_cut)) {
    restriction_tests <- .compare_measurement_tests(
      input$data, factors,
      syntax[joint],
      observed[[joint]], stats::setNames(orientation$sign_joint, keys),
      compare_efa, correlation_cut
    )
  }
  sample <- list(
    N_input = nrow(data), N_complete = sum(stats::complete.cases(
      input$data
    )),
    excluded_rows = setdiff(seq_len(nrow(data)), input$rows)
  )
  if (fiml) {
    sample$N_informative <- length(input$rows)
    sample$rows_by_fit <- lapply(specs, function(block) {
      used <- rowSums(!is.na(input$data[unlist(block, use.names = FALSE)]))
      input$rows[used > 0L]
    })
    names(sample$rows_by_fit) <- c(keys, "joint")
  }
  settings <- list(
    conf_level = conf_level, ci_method = ci_method, seed = seed,
    missing = if (fiml) "fiml" else "common complete cases",
    scaling = "std.all", estimator = "ML",
    orientation = "first listed item positive", bootstrap_scope =
      "all fits per draw",
    DMAR_version = as.character(utils::packageVersion("DMAR")),
    lavaan_version = as.character(utils::packageVersion("lavaan"))
  )
  structure(list(
    loadings = loadings, model_fit = model_fit, fits = fits,
    coefficients = coefficients, discriminant = discriminant,
    restriction_tests = restriction_tests,
    rows_used = input$rows, sample = sample, orientation = orientation,
    bootstrap = bootstrap, settings = settings
  ), class = "dmar_loading_comparison")
}

#' @export
print.dmar_loading_comparison <- function(x, ...) {
  cat(sprintf(
    "Standardized loadings on %d of %d supplied cases.\n",
    length(x$rows_used), x$sample$N_input
  ))
  columns <- c("factor", "item", "loading_alone", "loading_joint", "difference")
  if (x$bootstrap$requested > 0L) columns <- c(columns, "ci_lower", "ci_upper")
  print(x$loadings[columns], row.names = FALSE, ...)
  if (any(x$model_fit$just_identified %in% TRUE)) {
    cat(
      "Just-identified standalone models:",
      paste(
        x$model_fit$factor[
          x$model_fit$just_identified %in% TRUE & x$model_fit$model == "alone"
        ],
        collapse = ", "
      ), "\n"
    )
  }
  if (any(x$model_fit$status != "ok")) {
    print(x$model_fit[x$model_fit$status != "ok", c(
      "model", "factor",
      "status", "detail"
    )], row.names = FALSE)
  }
  if (x$bootstrap$requested > 0L) {
    cat(sprintf(
      "Paired bootstrap: %d usable of %d attempted (%s).\n",
      x$bootstrap$usable, x$bootstrap$attempted, x$bootstrap$status
    ))
  }
  invisible(x)
}
