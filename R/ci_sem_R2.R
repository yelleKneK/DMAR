#' Profile Likelihood Confidence Interval for a Latent Regression R Squared
#'
#' Estimate the proportion of variation in a latent outcome explained jointly
#' by its latent predictors. Pass the fitted maximum likelihood model directly.
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param fit A fitted single-group, single-level \code{lavaan::sem()} model
#'   with continuous indicators and an ordinary normal-theory maximum
#'   likelihood. The model may include a mean structure. Complete-data, listwise
#'   and full-information ML fits use their original observations or sample
#'   moments.
#' @param outcome Name of the latent outcome. May be omitted when exactly one
#'   latent variable has structural regression paths.
#' @param conf_level Confidence level for the two-sided interval.
#' @details For a latent regression with slope vector b, exogenous latent
#'   predictor covariance matrix P, and disturbance variance v, the target is
#'   \eqn{b'Pb/(b'Pb+v)}. At each proposed R squared the constraint fixes this
#'   fraction. All other free measurement and structural parameters are
#'   estimated again under the original likelihood. The upper limit is where
#'   twice the loss in log likelihood reaches the one-degree-of-freedom
#'   chi-square critical value. With one predictor the lower limit is found
#'   the same way; with two or more it inverts the joint test of zero slopes,
#'   as described below. This is an asymptotic interval for an identified
#'   model with an interior solution.
#'
#'   The selected outcome must have freely estimated slopes on exogenous latent
#'   predictors with positive definite covariance and disturbances uncorrelated
#'   with those predictors. The outcome cannot itself be a higher-order
#'   factor's indicator. Fixed measurement scales and fixed predictor
#'   covariances are allowed. The model must have no equality or inequality
#'   constraints across free parameters or user-specified parameter bounds.
#'   The method uses joint ML. Robust,
#'   weighted, clustered, ordinal and structural-after-measurement fits
#'   require other inference.
#'
#'   At zero explained variance all slopes equal zero. The function refits that
#'   nested model and uses one degree of freedom per freely estimated slope.
#'   With one predictor, the signed standardized slope is a regular parameter.
#'   When its interval includes zero, the R squared interval starts at zero;
#'   its upper limit comes from the farther of the two signed profile limits.
#'   With two or more predictors, zero explained variance is the single point
#'   at which every slope is zero, and there the likelihood ratio has one
#'   degree of freedom per slope rather than one. The lower limit therefore
#'   inverts the joint test: it is zero when the joint test retains zero at
#'   the interval's confidence level, and otherwise the R squared at which
#'   twice the loss in log likelihood reaches the chi-square critical value
#'   with one degree of freedom per slope. A lower limit from the
#'   one-degree-of-freedom value would exclude a population R squared of zero
#'   far more often than the confidence level allows. The upper limit inverts
#'   the one-degree-of-freedom statistic, as it does for one predictor.
#'
#'   At the opposite boundary, R squared of one, the outcome disturbance
#'   variance is zero. The upper limit is one when the likelihood ratio
#'   there does not exceed the cutoff. If an initial endpoint search fails,
#'   the function retries from nearby admissible fits. For one predictor,
#'   it can express the signed slope using the outcome's total variance and
#'   shorten a failed search step to find a verified interior crossing.
#'   When these searches still meet an inadmissible constrained fit, each
#'   constrained maximum is taken over the admissible parameter space, with
#'   every free variance at or above zero. The unrestricted fit must then
#'   lie inside that space. A variance resting at zero at a reported limit
#'   is named in \code{variance_at_zero}, after a check that moving it into
#'   the interior lowers the likelihood. The chi-square reference assumes
#'   population parameters inside the space; a population variance of zero
#'   changes the reference distribution.
#'   A numerical refusal alone does not establish a boundary. A fit with
#'   singular information also produces a refusal, including measurement
#'   blocks that lose identification when all slopes are zero. Weak
#'   identification and small samples can
#'   impair the chi-square approximation even when both endpoints are found.
#'   The nominal confidence level applies to the regular likelihood
#'   approximation. With two or more predictors and a population R squared
#'   of zero, the interval covers zero exactly when the joint test retains
#'   it, so its coverage there is one minus the actual size of that test.
#'   With weak loadings at small N the joint test rejects a true zero more
#'   often than its nominal level, and coverage at zero falls below the
#'   confidence level. In normal-data simulations with two or three
#'   correlated latent predictors, each measured by three indicators, the
#'   95 percent interval covered a zero R squared in .90 to .92 of the
#'   samples with a usable fit when the standardized loadings were .5 and
#'   N = 150, and in .93 to .96 with loadings of .8 or N = 400. At each
#'   nonzero R squared studied (.02 to .15) it covered in at least .96, and
#'   it was at most 16 percent wider than an interval with
#'   one-degree-of-freedom limits on both sides.
#' @return A one-row table with the outcome, \code{estimate}, \code{ci_lower},
#'   \code{ci_upper}, the joint zero-slopes test (\code{LR_zero},
#'   \code{df_zero}, \code{p_value}), \code{interval_status} and
#'   \code{variance_at_zero}. The values are on the R squared scale.
#'   \code{interval_status} is \code{interior} when both limits are
#'   likelihood-ratio crossings, \code{includes_zero} when the lower limit
#'   is zero, \code{reaches_one} when the upper limit is one, and
#'   \code{zero_to_one} when both hold. \code{variance_at_zero} names any
#'   variable whose free variance rests at zero at a limit, with that limit,
#'   and is otherwise missing.
#'   If both the estimate and joint test are available but endpoint computation
#'   fails, the \code{dmar_computation_failed} condition has a
#'   \code{partial_result} field. Its one-row table retains the estimate
#'   and joint test with missing limits and status \code{endpoint_unverified}.
#'   A handler can access this table as \code{e$partial_result}. Failures
#'   before the joint test is verified do not supply a partial result.
#' @references Cheung, M. W.-L. (2009). Constructing approximate confidence
#'   intervals for parameters with structural equation models.
#'   \emph{Structural Equation Modeling, 16}, 267--294.
#'   \doi{10.1080/10705510902751291}
#' @seealso \code{\link{ci_R2}} for ordinary multiple regression and
#'   \code{\link{sem_sam_standardized}} for standardized two-stage paths.
#' @examples
#' model <- "visual =~ x1 + x2 + x3
#'           textual =~ x4 + x5 + x6
#'           textual ~ visual"
#' fit <- lavaan::sem(model, data = lavaan::HolzingerSwineford1939)
#' ci_sem_R2(fit, outcome = "textual")
#' @export
ci_sem_R2 <- function(fit, outcome = NULL, conf_level = 0.95) {
  .dmar_check_conf_level(conf_level)
  spec <- .sem_R2_fit_spec(fit, outcome)
  profile <- .sem_R2_profile(fit, spec$pt, spec$opts, spec$outcome, spec$slopes)
  zero <- .sem_R2_zero_result(spec, profile)
  interval <- tryCatch(
    .sem_R2_fit_interval(fit, spec, zero, profile, conf_level),
    dmar_computation_failed = function(e) {
      zero$interval_status <- "endpoint_unverified"
      e$partial_result <- .as_dmar_tbl(zero, conf_level = conf_level)
      e$message <- paste(
        e$message,
        "The estimate and joint test are in the condition's 'partial_result'."
      )
      stop(e)
    }
  )
  .as_dmar_tbl(interval, conf_level = conf_level)
}

.sem_R2_fit_spec <- function(fit, outcome) {
  opts <- .sem_fit_check(fit)
  pt <- lavaan::parTable(fit)
  if (lavaan::lavInspect(fit, "ngroups") != 1L ||
        lavaan::lavInspect(fit, "nlevels") != 1L ||
        !identical(opts$estimator.orig, "ML") || opts$likelihood != "normal" ||
        !opts$se %in% c("none", "standard", "bootstrap") ||
        any(!opts$test %in% c("none", "standard", "browne.residual.nt",
                              "browne.residual.nt.model")) ||
        !isTRUE(opts$do.fit) || identical(opts$optim.method, "none") ||
        !opts$missing %in% c("listwise", "ml", "ml.x") ||
        isTRUE(opts$correlation) || isTRUE(opts$ridge) ||
        isTRUE(opts$optim.force.converged) ||
        length(fit@Data@sampling.weights) || length(fit@Data@cluster) ||
        length(lavaan::lavNames(fit, "ov.ord")) ||
        !is.null(fit@internal[["sam.method"]])) {
    .dmar_refuse_argument(
      paste0("Supply a single-group, single-level, continuous, ",
             "unweighted joint ML fit."),
      arg = "fit"
    )
  }
  if (any(pt$op %in% c("==", "<", ">")) ||
        any(is.finite(pt$lower[pt$free > 0L])) ||
        any(is.finite(pt$upper[pt$free > 0L])) ||
        anyDuplicated(pt$free[pt$free > 0L]) ||
        anyDuplicated(pt$label[pt$free > 0L & nzchar(pt$label)])) {
    .dmar_refuse_argument(
      paste0("The profile requires separately estimated free parameters ",
             "without parameter constraints or bounds."),
      arg = "fit"
    )
  }
  latent <- lavaan::lavNames(fit, "lv")
  outcomes <- intersect(unique(pt$lhs[pt$op == "~"]), latent)
  if (is.null(outcome) && length(outcomes) == 1L) outcome <- outcomes
  if (!is.character(outcome) || length(outcome) != 1L ||
        !outcome %in% outcomes) {
    .dmar_refuse_argument(
      c("Select one latent regression outcome from the fit: ",
        paste(outcomes, collapse = ", "), "."), arg = "outcome"
    )
  }
  slopes <- which(pt$lhs == outcome & pt$op == "~")
  parents <- pt$rhs[slopes]
  dependent <- c(pt$lhs[pt$op == "~"], pt$rhs[pt$op == "=~"])
  if (any(!parents %in% latent) || any(parents %in% dependent) ||
        any(pt$free[slopes] == 0L)) {
    .dmar_refuse_argument(
      paste0("The outcome needs free regression paths from exogenous ",
             "latent predictors."),
      arg = "outcome"
    )
  }
  if (outcome %in% pt$rhs[pt$op == "=~"]) {
    .dmar_refuse_argument(
      "The selected outcome is also an indicator of a higher-order factor.",
      arg = "outcome"
    )
  }
  disturbed <- pt$op == "~~" & (pt$free > 0L | pt$est != 0) &
    ((pt$lhs == outcome & pt$rhs %in% parents) |
       (pt$rhs == outcome & pt$lhs %in% parents))
  if (any(disturbed)) {
    .dmar_refuse_argument(
      "The outcome disturbance must be uncorrelated with its predictors.",
      arg = "fit"
    )
  }
  .sem_R2_check_information(fit, "The fitted model")
  r2 <- unname(lavaan::lavInspect(fit, "rsquare")[outcome])
  if (!is.finite(r2) || r2 < -1e-8 || r2 >= 1) {
    .dmar_refuse(
      paste0("The fitted R squared or its residual variance is outside ",
             "the profile's domain."),
      "inadmissible"
    )
  }
  list(pt = pt, opts = opts, outcome = outcome, slopes = slopes,
       r2 = max(0, r2))
}

.sem_R2_zero_result <- function(spec, profile) {
  zero <- profile(0)
  df <- length(spec$slopes)
  data.frame(term = spec$outcome, estimate = spec$r2, ci_lower = NA_real_,
             ci_upper = NA_real_, LR_zero = zero, df_zero = df,
             p_value = stats::pchisq(zero, df = df, lower.tail = FALSE),
             interval_status = NA_character_,
             variance_at_zero = NA_character_)
}

.sem_R2_fit_interval <- function(fit, spec, zero, profile, conf_level) {
  retrace <- function(total_variance = FALSE, bounded = FALSE) {
    traced <- .sem_R2_profile(
      fit, spec$pt, spec$opts, spec$outcome, spec$slopes, warm_start = TRUE,
      total_variance = total_variance, bounded = bounded
    )
    traced(0)
    traced
  }
  single <- length(spec$slopes) == 1L
  # A distant constrained optimizer start can converge to an improper
  # solution even when an admissible interior endpoint exists. Retrace the
  # profile from nearby verified fits before declaring it unavailable. For
  # one predictor, the same signed slope expressed with total outcome
  # variance avoids the diverging sqrt(q / (1 - q)) disturbance multiplier.
  # The last attempts maximize over the admissible space, where a nuisance
  # variance can rest at zero.
  attempts <- list(
    function() .sem_R2_complete_interval(zero, profile, conf_level),
    function() .sem_R2_complete_interval(zero, retrace(), conf_level)
  )
  if (single) {
    attempts <- c(attempts, function() {
      .sem_R2_complete_interval(zero, retrace(total_variance = TRUE),
                                conf_level, guarded = TRUE)
    })
  }
  if (.sem_R2_interior_fit(fit, spec$pt)) {
    attempts <- c(attempts, function() {
      .sem_R2_complete_interval(zero, retrace(bounded = TRUE), conf_level)
    })
    if (single) {
      attempts <- c(attempts, function() {
        .sem_R2_complete_interval(
          zero, retrace(total_variance = TRUE, bounded = TRUE), conf_level,
          guarded = TRUE
        )
      })
    }
  }
  for (attempt in attempts) {
    result <- tryCatch(attempt(), dmar_computation_failed = function(e) e)
    if (!inherits(result, "condition")) return(result)
  }
  stop(result)
}

# The admissible-space profile compares constrained maxima with an
# unrestricted maximum in the interior of that space.
.sem_R2_interior_fit <- function(fit, pt) {
  variances <- pt$op == "~~" & pt$lhs == pt$rhs & pt$free > 0L
  all(is.finite(pt$est[variances])) && all(pt$est[variances] > 0)
}

.sem_R2_complete_interval <- function(out, profile, conf_level,
                                      guarded = FALSE) {
  cutoff <- stats::qchisq(conf_level, df = 1L)
  state <- environment(profile)$state
  found <- new.env(parent = emptyenv())
  found$at_zero <- character(0)
  # Name the variances that rest on their zero bound at a reported limit of
  # the admissible-space profile.
  record <- function(q, side, direction = NULL) {
    if (!state$bounded || q <= 0) return(invisible())
    if (is.null(direction)) profile(q) else profile(q, direction)
    if (length(state$at_zero)) {
      found$at_zero <- c(found$at_zero, paste0(
        side, ": ", paste(state$at_zero, collapse = ", ")
      ))
    }
  }
  if (out$df_zero == 1L && out$LR_zero <= cutoff) {
    # Map the connected signed-slope profile interval through the square.
    # Both signs can explain the same proportion of variance. The union of
    # the two signed sets reaches one when either set does.
    searches <- lapply(c(-1, 1), function(direction) {
      tryCatch(
        .sem_R2_endpoint(function(q) profile(q, direction), 0, 1, cutoff,
                         guarded),
        dmar_computation_failed = function(e) e
      )
    })
    upper <- vapply(searches, function(x) {
      if (is.numeric(x)) x else NA_real_
    }, numeric(1L))
    if (anyNA(upper) && !isTRUE(any(upper == 1))) {
      failed <- searches[[which(is.na(upper))[1L]]]
      stop(failed)
    }
    out$ci_lower <- 0
    out$ci_upper <- max(upper, na.rm = TRUE)
    record(out$ci_upper, "upper", c(-1, 1)[which.max(upper)])
  } else {
    # The lower limit inverts the joint zero-slopes test, on one degree of
    # freedom per slope: zero when that test retains zero, and otherwise the
    # crossing of its cutoff. The upper limit inverts the one-degree-of-
    # freedom statistic. With one slope both cutoffs are the same.
    joint_cutoff <- stats::qchisq(conf_level, df = out$df_zero)
    lower <- function() {
      .sem_R2_endpoint(profile, out$estimate, 0, joint_cutoff, guarded)
    }
    out$ci_lower <- if (out$LR_zero <= joint_cutoff) {
      0
    } else if (guarded) {
      tryCatch(lower(), dmar_computation_failed = function(e) {
        .sem_R2_lower_from_zero(profile, out$estimate, joint_cutoff)
      })
    } else {
      lower()
    }
    out$ci_upper <- .sem_R2_endpoint(profile, out$estimate, 1, cutoff, guarded)
    record(out$ci_lower, "lower")
    record(out$ci_upper, "upper")
  }
  out$interval_status <- if (out$ci_lower == 0 && out$ci_upper == 1) {
    "zero_to_one"
  } else if (out$ci_lower == 0) {
    "includes_zero"
  } else if (out$ci_upper == 1) {
    "reaches_one"
  } else {
    "interior"
  }
  if (length(found$at_zero)) {
    out$variance_at_zero <- paste(found$at_zero, collapse = "; ")
  }
  out
}

# Wilks' reference requires local identification under the hypothesized value.
# A nonzero slope can identify a two-indicator block even when the null model
# does not. Equality rows leave the unrestricted free coordinates available.
.sem_R2_check_information <- function(fit, label) {
  info <- lavaan::lavInspect(fit, "information.expected")
  if (all(is.finite(info)) && all(diag(info) > 0)) {
    values <- eigen(stats::cov2cor(info), symmetric = TRUE,
                    only.values = TRUE)$values
    if (min(values) > length(values)*.Machine$double.eps*max(values)) {
      return(invisible(TRUE))
    }
  }
  .dmar_refuse(c(label, " has singular information for its free parameters."),
               "computation_failed")
}

# Build the scalar constraint from the fitted parameter table. An absent
# predictor covariance is fixed at zero. Fixed scaling parameters contribute
# their actual values. The original data and sample-statistic slots allow a
# saved fit to be used after its model call and source data leave scope.
# With bounded = TRUE every free variance is bounded below at zero, so each
# constrained maximum is taken over the admissible parameter space. The
# returned function records in `state$at_zero` the variables whose free
# variance rests on that bound in its latest verified fit.
.sem_R2_profile <- function(fit, pt, opts, outcome, slopes, warm_start = FALSE,
                            total_variance = FALSE, bounded = FALSE) {
  parents <- pt$rhs[slopes]
  parameter <- function(i) {
    if (pt$free[i] == 0L) {
      return(format(pt$est[i], digits = 17L, decimal.mark = "."))
    }
    if (nzchar(pt$label[i])) pt$label[i] else pt$plabel[i]
  }
  covariance <- function(a, b) {
    i <- which(pt$op == "~~" & ((pt$lhs == a & pt$rhs == b) |
                                  (pt$lhs == b & pt$rhs == a)))
    if (!length(i)) return("0")
    parameter(i)
  }
  b <- vapply(slopes, parameter, character(1L))
  terms <- unlist(lapply(seq_along(parents), function(i) {
    vapply(seq_len(i), function(j) {
      paste(if (i == j) 1 else 2, b[i], b[j],
            covariance(parents[i], parents[j]), sep = "*")
    }, character(1L))
  }), use.names = FALSE)
  numerator <- paste0("(", paste(terms, collapse = "+"), ")")
  residual <- covariance(outcome, outcome)
  disturbance <- which(pt$op == "~~" & pt$lhs == outcome & pt$rhs == outcome)
  only_slopes_free <- all(pt$free[-slopes] == 0L)
  variances <- which(pt$op == "~~" & pt$lhs == pt$rhs & pt$free > 0L)
  if (bounded) {
    pt$lower <- rep(-Inf, nrow(pt))
    pt$upper <- rep(Inf, nrow(pt))
    pt$lower[variances] <- 0
  }
  state <- new.env(parent = emptyenv())
  state$bounded <- bounded
  state$at_zero <- character(0)
  # At real trial variances this equals sqrt(abs(x)). Writing the fourth
  # root preserves lavaan's complex-step derivative at positive variances.
  rooted_variance <- function(x) paste0("((", x, ")^2)^0.25")
  opts$start <- unname(lavaan::coef(fit))
  opts$se <- "none"
  opts$test <- "none"
  opts$baseline <- FALSE
  pt$se <- NULL
  ll <- as.numeric(lavaan::logLik(fit))
  if (!is.finite(ll)) {
    .dmar_refuse("The fitted ML log likelihood is unavailable.",
                 "computation_failed")
  }
  decimal <- function(x) format(x, digits = 17L, decimal.mark = ".")
  if (warm_start) {
    cache <- new.env(parent = emptyenv())
    r2 <- unname(lavaan::lavInspect(fit, "rsquare")[outcome])
    cache$coordinates <- if (length(b) == 1L) {
      sign(pt$est[slopes])*sqrt(max(0, r2))
    } else {
      r2
    }
    cache$starts <- list(opts$start)
  }
  unavailable <- function() {
    .dmar_refuse(
      paste0("The constrained refit did not reproduce an admissible ",
             "solution at the requested R squared."),
      "computation_failed"
    )
  }
  value_at <- function(i, start) {
    if (!length(i)) return(0)
    if (pt$free[i] > 0L) start[pt$free[i]] else pt$est[i]
  }
  covariance_row <- function(a, b) {
    which(pt$op == "~~" & ((pt$lhs == a & pt$rhs == b) |
                             (pt$lhs == b & pt$rhs == a)))
  }
  # With two or more slopes the constraint is quadratic in the slopes, so its
  # gradient in them vanishes where every slope is zero, and an optimizer
  # started there does not move toward a positive R squared. A start whose
  # R squared is far below the requested one is moved along its own slope
  # direction (equal slopes when every slope is zero) to half the requested
  # odds. A start that already satisfies the constraint can stop the
  # constrained optimizer where it began, short of the constrained maximum.
  toward <- function(start, q) {
    if (length(b) < 2L || q <= 0 || q >= 1) return(start)
    phi <- outer(seq_along(parents), seq_along(parents), Vectorize(
      function(i, j) value_at(covariance_row(parents[i], parents[j]), start)
    ))
    slope <- start[pt$free[slopes]]
    explained <- drop(t(slope) %*% phi %*% slope)
    v <- value_at(disturbance, start)
    if (!is.finite(explained) || !is.finite(v) || v <= 0 ||
          explained/(explained + v) >= q/100) {
      return(start)
    }
    direction <- if (sum(slope^2) > 0) slope else rep(1, length(slope))
    size <- drop(t(direction) %*% phi %*% direction)
    if (!is.finite(size) || size <= 0) return(start)
    start[pt$free[slopes]] <- direction*sqrt(q/(1 - q)*v/size/2)
    start
  }
  # One constrained maximum at R squared q. `fixed` holds free variances
  # (rows of pt) held at stated positive values.
  refit <- function(q, direction, start, fixed = NULL) {
    if (q == 1 && (!length(disturbance) || pt$free[disturbance] == 0L)) {
      .dmar_refuse(
        "A fixed outcome disturbance variance cannot reach R squared of one.",
        "computation_failed"
      )
    }
    constraints <- pt[rep(1L, if (q == 0) length(b) else 1L), , drop = FALSE]
    constraints$id <- nrow(pt) + seq_len(nrow(constraints))
    constraints$op <- "=="
    constraints$block <- constraints$group <- constraints$free <- 0L
    constraints$plabel <- constraints$label <- ""
    constraints$user <- 1L
    constraints$exo <- constraints$est <- constraints$start <- 0
    constraints$ustart <- NA_real_
    if (q == 0) {
      constraints$lhs <- b
      constraints$rhs <- "0"
    } else if (q == 1) {
      # The latent outcome is an exact combination of its predictors.
      constraints$lhs <- residual
      constraints$rhs <- "0"
    } else if (length(b) == 1L) {
      # A linear dependence on the slope also supplies a gradient at zero.
      # Absolute values extend the equation over temporary optimizer trials;
      # only an admissible solution at the requested R squared is accepted.
      constraints$lhs <- paste(b, rooted_variance(covariance(parents, parents)),
                               sep = "*")
      if (total_variance) {
        constraints$rhs <- paste(decimal(direction*sqrt(q)),
                                 rooted_variance(paste(numerator, residual,
                                                       sep = "+")),
                                 sep = "*")
      } else {
        constraints$rhs <- paste(decimal(direction*sqrt(q/(1 - q))),
                                 rooted_variance(residual), sep = "*")
      }
    } else {
      constraints$lhs <- paste(numerator, decimal(1 - q), sep = "*")
      constraints$rhs <- paste(residual, decimal(q), sep = "*")
    }
    if (length(fixed)) {
      held <- constraints[rep(1L, length(fixed)), , drop = FALSE]
      held$id <- nrow(pt) + nrow(constraints) + seq_along(fixed)
      held$lhs <- vapply(as.integer(names(fixed)), parameter, character(1L))
      held$rhs <- decimal(unname(fixed))
      constraints <- rbind(constraints, held)
    }
    opts$start <- if (length(fixed)) start else toward(start, q)
    profile_model <- rbind(pt, constraints)
    if (only_slopes_free && (q == 0 || length(b) == 1L)) {
      # The restriction determines every free coefficient. Retain the full
      # parameter table for the identification check and evaluate the known
      # point directly. A constrained optimizer has no directions to search.
      profile_model <- pt
      opts$optim.method <- "none"
      opts$start[] <- if (q == 0) {
        0
      } else {
        direction*sqrt(q/(1 - q)*as.numeric(residual)/
                         as.numeric(covariance(parents, parents)))
      }
    }
    constrained <- tryCatch(suppressWarnings(lavaan::lavaan(
      model = profile_model, slot_options = opts,
      slot_data = fit@Data, slot_sample_stats = fit@SampleStats
    )), error = function(e) {
      .dmar_refuse(
        c("The constrained ML refit failed at R squared = ", format(q),
          ". ", conditionMessage(e)),
        "computation_failed"
      )
    })
    lr <- 2*(ll - as.numeric(lavaan::logLik(constrained)))
    observed <- unname(lavaan::lavInspect(constrained, "rsquare")[outcome])
    estimates <- unname(lavaan::coef(constrained))
    wrong_direction <- (total_variance || q == 1) && q > 0 &&
      length(b) == 1L && sign(estimates[pt$free[slopes]]) != direction
    if (!isTRUE(lavaan::lavInspect(constrained, "converged")) ||
          isTRUE(wrong_direction) ||
          !.sem_R2_admissible(constrained, q == 1) ||
          !is.finite(lr) || lr < -1e-5 || !is.finite(observed) ||
          abs(observed - q) > 5e-6) {
      unavailable()
    }
    .sem_R2_check_information(
      constrained, paste0("The constrained refit at R squared = ", format(q))
    )
    list(lr = lr, estimates = estimates)
  }
  function(q, direction = sign(pt$est[slopes[1L]])) {
    start <- opts$start
    if (warm_start) {
      coordinate <- if (length(b) == 1L) direction*sqrt(q) else q
      # A signed-slope interval needs the same branch or its shared zero.
      same <- which(cache$coordinates*coordinate >= 0)
      if (length(same)) {
        nearest <- same[which.min(abs(cache$coordinates[same] - coordinate))]
        start <- cache$starts[[nearest]]
      }
    }
    result <- refit(q, direction, start)
    state$at_zero <- character(0)
    if (bounded) {
      # At R squared of one the restriction itself sets the disturbance to
      # zero; only the other variances can rest on their bounds.
      nuisance <- if (q == 1) setdiff(variances, disturbance) else variances
      near <- nuisance[result$estimates[pt$free[nuisance]] <=
                         1e-3*pt$est[nuisance]]
      if (length(near)) {
        # A bounded optimizer can stop short of a bound. Keep the better of
        # its fit and the fit holding the nearly resting variances at zero.
        held <- result$estimates
        held[pt$free[near]] <- 0
        at_bound <- stats::setNames(rep(0, length(near)), near)
        zeroed <- tryCatch(refit(q, direction, held, at_bound),
                           dmar_computation_failed = function(e) NULL)
        if (!is.null(zeroed) && zeroed$lr < result$lr) result <- zeroed
      }
      resting <- nuisance[result$estimates[pt$free[nuisance]] <= 1e-8]
      if (length(resting)) {
        # Kuhn-Tucker check: moving each resting variance into the interior
        # with the other parameters estimated again must not raise the
        # likelihood.
        fixed <- stats::setNames(1e-3*pt$est[resting], resting)
        inside <- result$estimates
        inside[pt$free[resting]] <- fixed
        moved <- refit(q, direction, inside, fixed)
        if (moved$lr < result$lr - 1e-6) unavailable()
        state$at_zero <- pt$lhs[resting]
      }
    }
    if (warm_start && !coordinate %in% cache$coordinates) {
      cache$coordinates <- c(cache$coordinates, coordinate)
      cache$starts[[length(cache$starts) + 1L]] <- result$estimates
    }
    max(0, result$lr)
  }
}

# Admissibility of a constrained refit. At R squared of one the latent
# covariance matrix is singular by construction; it must still be positive
# semidefinite, as the residual matrices must be.
.sem_R2_admissible <- function(fit, at_one = FALSE) {
  if (isTRUE(suppressWarnings(.sem_admissible(fit, explain = FALSE)))) {
    return(TRUE)
  }
  if (!at_one) {
    return(FALSE)
  }
  problems <- .sem_inadmissible_conditions(fit)
  if (any(problems$reason == "negative_variance")) {
    return(FALSE)
  }
  est <- lavaan::lavInspect(fit, "est")
  .sem_psd(lavaan::lavInspect(fit, "cov.lv")) && .sem_psd(est$theta) &&
    .sem_psd(est$psi)
}

.sem_R2_lower_from_zero <- function(profile, estimate, cutoff) {
  # The verified joint-null fit is outside this single-slope interval and
  # its unrestricted MLE is inside. A failed nuisance fit between them
  # can block searches approaching a regular lower limit from the MLE.
  f <- function(t) profile(t^2) - cutoff
  null <- f(0)
  if (null <= 0) {
    .dmar_refuse("The zero restriction did not bracket a positive lower limit.",
                 "computation_failed")
  }
  root <- stats::uniroot(f, c(0, sqrt(estimate)), f.lower = null,
                         f.upper = -cutoff, tol = 1e-10)$root^2
  step <- min(root/2, (estimate - root)/2, 1e-4)
  if (step <= 0 || abs(profile(root) - cutoff) > 1e-4 ||
        profile(root - step) <= cutoff || profile(root + step) >= cutoff) {
    .dmar_refuse(
      "The lower profile crossing could not be verified on both sides.",
      "computation_failed"
    )
  }
  root
}

.sem_R2_endpoint <- function(profile, estimate, boundary, cutoff,
                             guarded = FALSE) {
  # Approach the boundary instead of setting a variance to zero or beginning
  # the optimization at a singular model. Stop at the first cutoff crossing.
  inside <- estimate
  fractions <- c(0.10, 0.25, 0.50, 0.75, 0.90, 0.97, 0.995, 0.9999)
  # Zero is an identified joint slopes restriction already verified by the
  # fitted-model test. A barely rejected null can put a positive lower limit
  # between zero and even the nearest positive probe.
  if (boundary == 0) fractions <- c(fractions, 1)
  for (fraction in fractions) {
    outside <- estimate + fraction*(boundary - estimate)
    if (guarded) {
      # A proposed step can jump past an interior crossing into a region
      # with an inadmissible nuisance fit. Bisect only the failed step.
      # A refusal supplies neither a likelihood value nor an interval limit.
      evaluate <- function(q) {
        tryCatch(profile(q) - cutoff,
                 dmar_computation_failed = function(e) NA_real_)
      }
      value <- evaluate(outside)
      if (is.na(value)) {
        failed <- outside
        for (attempt in seq_len(12L)) {
          outside <- (inside + failed)/2
          value <- evaluate(outside)
          if (is.na(value)) {
            failed <- outside
          } else if (value >= 0) {
            break
          } else {
            inside <- outside
          }
        }
        if (is.na(value) || value < 0) {
          .dmar_refuse(
            paste0("The profile could not verify a likelihood-ratio ",
                   "crossing before a constrained fit failed."),
            "computation_failed"
          )
        }
      }
    } else {
      value <- profile(outside) - cutoff
    }
    if (value >= 0) {
      interval <- sort(c(inside, outside))
      if (guarded) {
        root <- stats::uniroot(function(t) profile(t^2) - cutoff,
                               sqrt(interval), tol = 1e-10)$root^2
      } else {
        root <- stats::uniroot(function(q) profile(q) - cutoff, interval,
                               tol = 1e-8)$root
      }
      if (!guarded && interval[1L] == 0 &&
            (root == 0 || abs(profile(root) - cutoff) > 1e-4)) {
        # The signed-slope profile changes smoothly in sqrt(R squared)
        # near zero. R-squared tolerances alone can round a root to zero.
        root <- stats::uniroot(function(t) profile(t^2) - cutoff,
                               sqrt(interval), tol = 1e-11)$root^2
      }
      if ((boundary == 0 && root <= 0) || root >= 1 ||
            abs(profile(root) - cutoff) > 1e-4) {
        .dmar_refuse(
          "The profile endpoint did not reach the likelihood-ratio cutoff.",
          "computation_failed"
        )
      }
      return(root)
    }
    inside <- outside
  }
  if (boundary == 1) {
    # The R squared domain ends at one, where the outcome disturbance
    # variance is zero. The set reaches one when the likelihood ratio there
    # does not exceed the cutoff; otherwise the crossing lies just below it.
    value <- profile(1) - cutoff
    if (value <= 0) {
      return(1)
    }
    root <- stats::uniroot(function(q) profile(q) - cutoff, c(inside, 1),
                           f.upper = value, tol = 1e-10)$root
    if (root < 1 && abs(profile(root) - cutoff) <= 1e-4) {
      return(root)
    }
  }
  .dmar_refuse("The likelihood profile did not bracket an interior endpoint.",
               "computation_failed")
}
