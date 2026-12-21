#' Bootstrap the Selection Frequency of Competing SEMs
#'
#' Resamples cases once per draw, fits every candidate to those same cases,
#' and compares their information criteria. Observed rankings come from
#' \code{\link{compare_sem}}. Supply jointly comparable, prespecified models.
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param fits Named list of two or more admissible lavaan maximum likelihood
#'   fits to the same raw continuous-variable data. With multiple groups,
#'   cases are resampled within group and observed group sizes stay fixed.
#' @param criterion One of \code{"BIC"}, \code{"AIC"}, \code{"SABIC"},
#'   or \code{"HBIC"}. The original and bootstrap comparisons use the
#'   same criterion and penalty.
#' @param B Number of paired bootstrap attempts, a positive integer.
#' @param seed Optional integer seed. A supplied seed restores the caller's
#'   random number stream on return.
#' @param tie_tolerance Absolute difference from the minimum criterion
#'   at which models are considered tied, in criterion units.
#' @details Selection frequencies describe stability under case resampling
#'   of the observed data and the candidate set. They do not estimate a
#'   posterior probability for a model or guarantee replication. The
#'   denominator is the number of draws in which every candidate produced
#'   a converged, admissible fit and a finite criterion. A model in a tie
#'   receives equal credit with the other tied models. Sole wins and ties
#'   are also reported as counts. If every comparison fails, the frequency
#'   is undefined. The per-model status records the first fitting or
#'   evaluation error within each model in each draw.
#'
#'   Cases must be independent within each group. Observed missingness
#'   patterns travel with case draws when the fits used FIML. A covariance
#'   matrix alone, auxiliary-variable fits, two-stage likelihoods, sampling
#'   weights and clustered observations require different resampling designs.
#' @return A named list. \code{observed} is the original comparison.
#'   \code{selection} gives per-model sole wins, tied-best counts, and the
#'   split-tie selection share. \code{counts} records attempts, usable and
#'   failed comparisons, and usable ties. \code{draws} retains the criterion,
#'   status and selection credit for each attempt and model.
#' @references Lubke, G. H., & Campbell, I. (2016). Inference based on the
#'   best-fitting model can contribute to the replication crisis.
#'   \emph{Structural Equation Modeling, 23}, 479--490.
#'   \doi{10.1080/10705511.2016.1141355}
#'
#'   Lubke, G. H., Campbell, I., McArtor, D., Miller, P., Luningham, J., &
#'   van den Berg, S. M. (2017). Assessing model selection uncertainty
#'   using a bootstrap approach: An update. \emph{Structural Equation
#'   Modeling, 24}, 230--245. \doi{10.1080/10705511.2016.1252265}
#' @examples
#' a <- lavaan::cfa("v =~ x1 + x2 + x3 + x4",
#'                  data = lavaan::HolzingerSwineford1939)
#' b <- update(a, model = "v =~ x1 + x2 + x3 + x4; x2 ~~ x3")
#' # A small resample count keeps this example brief.
#' sem_selection_stability(list(a = a, b = b), B = 5, seed = 140)
#' @export
sem_selection_stability <- function(fits, criterion = "BIC", B = 1000L,
                                    seed = NULL, tie_tolerance = 1e-8) {
  criterion <- .sem_ic_match(criterion, "criterion", several = FALSE)
  if (!criterion %in% c("AIC", "BIC", "SABIC", "HBIC")) {
    .dmar_refuse_argument("Use AIC, BIC, SABIC, or HBIC for selection rates.",
                          arg = "criterion")
  }
  B <- .dmar_check_count(B, "B")
  .sem_scalar(tie_tolerance, "tie_tolerance", 0)
  observed <- compare_sem(fits, criterion)
  first <- fits[[1L]]
  if (is.null(lavaan::lavInspect(first, "case.idx"))) {
    .dmar_refuse_argument("Case resampling requires fitted raw observations.",
                          arg = "fits")
  }
  Y <- lavaan::lavInspect(first, "data")
  groups <- lavaan::lavInspect(first, "group.label")
  if (lavaan::lavInspect(first, "ngroups") == 1L) Y <- list(Y)
  specs <- lapply(fits, function(fit) {
    opt <- lavaan::lavInspect(fit, "options")
    if (!opt[["missing"]] %in% c("listwise", "ml", "ml.x") ||
          length(.sem_aux_names(fit)) || length(fit@Data@cluster) ||
          isTRUE(opt[[".sampling.weights"]])) {
      .dmar_refuse_argument(
        c("Case resampling requires independent, unweighted raw cases, ",
          "listwise deletion or FIML, and ordinary observed model variables."),
        arg = "fits"
      )
    }
    opt$se <- "none"
    opt$test <- "standard"
    opt$baseline <- FALSE
    opt$warn <- FALSE
    opt$verbose <- FALSE
    list(pt = as.list(lavaan::parTable(fit)), model = fit@Model,
         group = if (length(Y) > 1L) lavaan::lavInspect(fit, "group"),
         options = opt)
  })
  .dmar_local_seed(seed)
  sizes <- vapply(Y, nrow, integer(1L))
  rows <- lapply(seq_len(B), function(i) {
    lapply(sizes, function(n) sample.int(n, replace = TRUE))
  })
  K <- length(fits)
  criteria <- matrix(NA_real_, B, K)
  status <- matrix("ok", B, K)
  for (b in seq_len(B)) {
    for (k in seq_along(specs)) {
      spec <- specs[[k]]
      value <- tryCatch({
        fit <- suppressWarnings(.sem_case_refit(
          rows[[b]], Y, spec$group, groups, spec$pt, spec$model, spec$options
        ))
        ic <- suppressWarnings(sem_information_criteria(fit,
                                                        measures = criterion))
        ic$value[ic$term == criterion]
      }, error = identity)
      if (inherits(value, "error")) {
        status[b, k] <- conditionMessage(value)
      } else if (length(value) == 1L && is.finite(value)) {
        criteria[b, k] <- value
      } else {
        status[b, k] <- "Nonfinite information criterion."
      }
    }
  }
  usable <- stats::complete.cases(criteria)
  credit <- matrix(NA_real_, B, K)
  for (b in which(usable)) {
    best <- criteria[b, ] - min(criteria[b, ]) <= tie_tolerance
    credit[b, ] <- best/sum(best)
  }
  selection <- data.frame(
    model = names(fits), sole_wins = colSums(credit == 1, na.rm = TRUE),
    tied_best = colSums(credit > 0 & credit < 1, na.rm = TRUE),
    share = if (any(usable)) colMeans(credit[usable, , drop = FALSE]) else
      rep(NA_real_, K)
  )
  draws <- data.frame(
    attempt = rep(seq_len(B), K), model = rep(names(fits), each = B),
    value = as.vector(criteria), status = as.vector(status),
    credit = as.vector(credit)
  )
  list(observed = observed, selection = selection, counts = c(
    attempted = B, usable = sum(usable), failed = sum(!usable),
    tied = sum(rowSums(credit > 0, na.rm = TRUE) > 1)
  ), draws = draws, criterion = criterion, tie_tolerance = tie_tolerance)
}
