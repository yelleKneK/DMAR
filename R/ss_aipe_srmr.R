#' Plan Sample Size for Accuracy in Estimating the Population SRMR
#'
#' At each candidate sample size, simulate independent complete studies
#' from a specified population covariance matrix, refit the analysis
#' model, and run \code{\link{sem_residual_fit}}. The interval whose width
#' is planned is its normal-reference interval centered on the unbiased
#' estimator of covariance SRMR (Maydeu-Olivares, 2017).
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param model Character lavaan syntax for the analysis model on the
#'   variables in \code{true_cov_matrix}. The fitted model must have
#'   positive degrees of freedom. Observed predictors are random. All
#'   responses have population mean zero; the target is covariance misfit.
#' @param true_cov_matrix Named positive-definite population covariance
#'   matrix. It can be obtained from \code{\link{cov_sem}}. A separate
#'   fit of the analysis model to this matrix gives the population SRMR
#'   against which the generated intervals are checked.
#' @param width Positive target for the full width (upper minus lower)
#'   of the SRMR interval.
#' @param N Integer candidate sample sizes greater than the variable count.
#'   The selected sample size is the smallest evaluated value meeting the
#'   stated criterion. Supply a scientifically relevant grid.
#' @param assurance Optional probability in (0, 1). When supplied, the
#'   observed proportion of all attempted studies yielding a usable interval
#'   no wider than \code{width} must attain this level. Otherwise the
#'   criterion is mean interval width among usable studies. Both the
#'   number of usable studies and the precision of this conditional mean
#'   accompany that criterion.
#' @param distribution Joint population distribution. \code{"normal"}
#'   uses Gaussian responses. \code{"t"} uses an elliptical
#'   multivariate Student distribution.
#' @param estimator Raw-study analysis estimator. \code{"ML"} uses
#'   normal-theory residual inference; \code{"MLR"} uses fourth moments
#'   estimated from the raw responses. The default selects ML when
#'   planning normal responses and MLR for Student responses. The
#'   sensitivity function inherits the plan's estimator unless changed
#'   explicitly, so a population change can be examined on its own.
#' @param df_t Degrees of freedom of the Student population, greater
#'   than four for finite fourth moments. Its scale is adjusted so
#'   \code{true_cov_matrix} is the covariance matrix.
#' @param conf_level Nominal confidence level of the residual interval,
#'   default 0.90 as in \code{\link{sem_residual_fit}}.
#' @param G Number of independently generated studies per sample size.
#'   Increase it for a precise planning decision.
#' @param seed Optional local random seed. A supplied seed preserves
#'   the calling session's random-number state.
#' @param progress Optional callback \code{progress(done, total)} after
#'   each attempted study. Returning \code{FALSE} cancels the run.
#' @return A \code{\link{dmar_tbl}} with one row per candidate N.
#'   It reports the population SRMR, mean width, its Monte Carlo
#'   standard error, usable/failed counts, width assurance and its 95
#'   percent Wilson Monte Carlo interval, and coverage conditional on a
#'   usable interval with its corresponding Wilson interval. Unconditional
#'   coverage counts usable intervals covering the target among all attempts.
#'   The \code{selected_N} attribute is the smallest candidate meeting
#'   the empirical criterion or \code{NA_integer_}. Selection uses
#'   estimates with Monte Carlo error. The \code{studies} attribute keeps
#'   one row per attempt with its estimate, limits, status and diagnostic.
#'   \code{design} records the population and analysis settings.
#' @details Coverage and width are distinct operating characteristics.
#'   When the population SRMR is zero the unbiased estimate can be at a
#'   boundary. The actual limits from \code{sem_residual_fit()} are used,
#'   including finite negative lower limits. Normal and Student populations
#'   here are symmetric and complete; studies with clustering, missing
#'   values, skew, ordinal responses or multiple groups require a different
#'   simulation design. Sample sizes near a selection boundary benefit from
#'   independent replication using \code{\link{ss_aipe_srmr_sensitivity}}.
#'   In eight controlled simulations with one omitted residual covariance,
#'   independent validation at the selected N gave 83 to 92 percent
#'   coverage for a nominal 90 percent interval (100 studies per design).
#'   With six equally loading items, N = 200 and zero population SRMR,
#'   94 of 120 Gaussian/ML intervals covered; the limit at zero warrants
#'   a separate check in a design that anticipates exact fit.
#' @references Maydeu-Olivares, A. (2017). Assessing the size of model misfit
#'   in structural equation models. \emph{Psychometrika, 82}, 533--558.
#'   \doi{10.1007/s11336-016-9552-7}.
#' @examples
#' V <- matrix(.35, 4, 4)
#' diag(V) <- 1
#' dimnames(V) <- list(letters[1:4], letters[1:4])
#' # Two draws illustrate the output. A design decision needs many more.
#' ss_aipe_srmr("f =~ a + b + c + d", V, width = .12, N = 150, G = 2)
#' @export
ss_aipe_srmr <- function(model, true_cov_matrix, width, N, assurance = NULL,
                         distribution = c("normal", "t"), df_t = 8,
                         conf_level = 0.90, G = 200L, seed = NULL,
                         progress = NULL,
                         estimator = NULL) {
  .fa_require_lavaan()
  if (!missing(distribution)) .dmar_check_method(distribution, "distribution")
  distribution <- match.arg(distribution)
  if (is.null(estimator)) {
    estimator <- if (distribution == "t") "MLR" else "ML"
  } else if (!is.character(estimator) || length(estimator) != 1L ||
               !estimator %in% c("ML", "MLR")) {
    .dmar_refuse_argument("The interval procedure supports ML or MLR.",
      arg = "estimator"
    )
  }
  if (!is.character(model) || !length(model) || anyNA(model) || any(!nzchar(
    model
  ))) {
    .dmar_refuse_argument("Supply lavaan syntax for the analysis model.",
      arg = "model"
    )
  }
  S <- true_cov_matrix
  if (!is.matrix(S) || !is.numeric(S) || nrow(S) < 2L || nrow(S) != ncol(S) ||
        is.null(colnames(S)) || anyNA(colnames(S)) ||
        any(!nzchar(colnames(S))) ||
        anyDuplicated(colnames(S)) || !identical(rownames(S), colnames(S)) ||
        any(!is.finite(S)) || !isSymmetric(S) ||
        min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    .dmar_refuse_argument(
      base::c(
        "Supply a symmetric positive-definite population covariance matrix ",
        "with matching, unique variable names."
      ),
      arg = "true_cov_matrix"
    )
  }
  p <- ncol(S)
  if (!is.numeric(N) || !length(N) || any(!is.finite(N)) || any(N <= p) ||
        any(N %% 1 != 0) || any(N > .Machine$integer.max)) {
    .dmar_refuse_argument(
      base::c(
        "Each candidate N must be a whole number greater than the number ",
        "of variables."
      ),
      arg = "N"
    )
  }
  N <- sort(unique(as.integer(N)))
  .sem_scalar(width, "width", 0, strict = TRUE)
  .sem_probability(conf_level, "conf_level")
  if (!is.null(assurance)) .sem_probability(assurance, "assurance")
  if (distribution == "t") .sem_scalar(df_t, "df_t", 4, strict = TRUE)
  .dmar_check_count(G, "G", min = 2L)
  if (G*length(N) > .Machine$integer.max) {
    .dmar_refuse_argument(
      "Too many simulated studies across the candidate sample sizes.",
      arg = "G"
    )
  }
  .dmar_check_seed(seed)
  progress <- .check_progress(progress)
  .dmar_local_seed(seed)

  # The likelihood projection on the population covariance is independent
  # of this effective N. Disabling rescaling preserves the supplied matrix.
  pop <- .lavaan_no_correlation_note(lavaan::sem(model,
    sample.cov = S, sample.nobs = 10000L,
    sample.cov.rescale = FALSE, fixed.x = FALSE,
    estimator = "ML",
    sample.mean = stats::setNames(numeric(p), colnames(S))
  ))
  .sem_fit_check(pop)
  variables <- lavaan::lavNames(pop, "ov")
  if (!setequal(variables, colnames(S)) ||
        !isTRUE(lavaan::fitMeasures(pop, "df") > 0)) {
    .dmar_refuse_argument(
      base::c(
        "The population fit must use every named variable in a model with ",
        "positive degrees of freedom."
      ),
      arg = "model"
    )
  }
  implied <- lavaan::lavInspect(pop, "implied")$cov[colnames(S), colnames(S)]
  residual <- (S - implied)/sqrt(outer(diag(S), diag(S)))
  target <- sqrt(mean(residual[lower.tri(residual, diag = TRUE)]^2))
  root <- chol(S)
  total <- as.integer(length(N)*G)
  studies <- vector("list", total)
  at <- 0L
  for (n in N) for (g in seq_len(G)) {
    at <- at + 1L
    X <- matrix(stats::rnorm(n*p), n, p) %*% root
    if (distribution == "t") X <- X*sqrt((df_t - 2)/stats::rchisq(n, df_t))
    collect <- .dmar_notes()
    z <- tryCatch(withCallingHandlers(
      {
        fit <- lavaan::sem(model,
          data = as.data.frame(X), estimator = estimator,
          fixed.x = FALSE, meanstructure = TRUE
        )
        tab <- sem_residual_fit(fit, conf_level = conf_level)
        tab$value[match(c(
          "unbiased_srmr", "unbiased_srmr_ci_lower",
          "unbiased_srmr_ci_upper"
        ), tab$term)]
      },
      warning = function(w) {
        collect(conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ), error = identity)
    status <- "usable"
    if (inherits(z, "error")) {
      status <- "failed"
      collect(conditionMessage(z))
      z <- rep(NA_real_, 3L)
    } else if (any(!is.finite(z)) || z[3L] < z[2L]) {
      status <- "undefined"
      collect("The fitted model did not give a finite ordered interval.")
    }
    studies[[at]] <- data.frame(
      N = n, replicate = g, estimate = z[1L],
      ci_lower = z[2L], ci_upper = z[3L], status = status,
      diagnostic = paste(collect(), collapse = " ")
    )
    .boot_progress(progress, at, total)
  }
  studies <- do.call(rbind, studies)
  rows <- lapply(N, function(n) {
    sample <- studies[studies$N == n & studies$status == "usable", ,
      drop = FALSE
    ]
    usable <- nrow(sample)
    widths <- sample$ci_upper - sample$ci_lower
    narrow <- sum(widths <= width)
    cover <- sum(sample$ci_lower <= target & target <= sample$ci_upper)
    limits <- function(successes, attempts) {
      if (!attempts) return(c(NA_real_, NA_real_))
      ci <- ci_proportion(successes, attempts)
      ci$value[match(c("ci_lower", "ci_upper"), ci$term)]
    }
    wa <- limits(narrow, G)
    cv <- limits(cover, usable)
    data.frame(
      N = n, population_srmr = target, attempted = G, usable = usable,
      failed = G - usable, mean_width = if (usable) mean(widths) else NA_real_,
      mean_width_mcse = if (usable > 1L) stats::sd(widths)/sqrt(
        usable
      ) else NA_real_,
      narrow = narrow, width_assurance = narrow/G, assurance_mc_lower = wa[1L],
      assurance_mc_upper = wa[2L], covered = cover,
      coverage = if (usable) cover/usable else NA_real_, coverage_mc_lower = cv[
        1L
      ],
      coverage_mc_upper = cv[2L], unconditional_coverage = cover/G
    )
  })
  out <- do.call(rbind, rows)
  met <- if (is.null(assurance)) is.finite(out$mean_width) & out$mean_width <=
    width else out$width_assurance >= assurance
  attr(out, "selected_N") <- if (any(met)) min(out$N[met]) else NA_integer_
  attr(out, "studies") <- studies
  attr(out, "design") <- list(
    model = model, true_cov_matrix = S, width = width,
    N = N,
    assurance = assurance, conf_level = conf_level, G = G, distribution =
      distribution,
    df_t = df_t, estimator = estimator, seed = seed
  )
  .as_dmar_tbl(out, subclass = "dmar_ss_srmr")
}

#' Reassess an SRMR Interval-Width Target in Another Population
#'
#' Generate fresh studies at the sample size selected by
#' \code{\link{ss_aipe_srmr}} under an alternative covariance matrix or
#' distribution. The measurement model, interval level, width target
#' and assurance criterion come from the original plan.
#' The example requires the suggested package \pkg{lavaan}.
#'
#' @param plan A result of \code{\link{ss_aipe_srmr}}.
#' @param true_cov_matrix Covariance of the sensitivity population. The
#'   default reruns the original population as a replication.
#' @param specified_N Optional explicit N, including when the candidate
#'   grid produced no selected N.
#' @param distribution,df_t Sensitivity population family and Student
#'   degrees of freedom. Defaults inherit the plan.
#' @param G Number of new studies. Defaults to the original number. Use a
#'   fresh seed for an independent replication of an earlier seeded study.
#' @inheritParams ss_aipe_srmr
#' @return A one-row \code{\link{ss_aipe_srmr}} result on the new
#'   population, with \code{planned_N} giving the original selection.
#' @examples
#' V <- matrix(.4, 4, 4)
#' diag(V) <- 1
#' dimnames(V) <- list(letters[1:4], letters[1:4])
#' plan <- ss_aipe_srmr("f =~ a + b + c + d", V, .1, N = 150L, G = 2)
#' ss_aipe_srmr_sensitivity(plan, distribution = "t", specified_N = 150L, G = 2)
#' @export
ss_aipe_srmr_sensitivity <- function(
  plan, true_cov_matrix = NULL,
  specified_N = NULL,
  distribution = NULL, df_t = NULL,
  G = NULL, seed = NULL, progress = NULL,
  estimator = NULL
) {
  design <- attr(plan, "design", exact = TRUE)
  if (!inherits(plan, "dmar_ss_srmr") || !is.list(design)) {
    .dmar_refuse_argument("Supply an SRMR planning result.", arg = "plan")
  }
  selected <- attr(plan, "selected_N", exact = TRUE)
  n <- specified_N %||% selected
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n)) {
    .dmar_refuse_argument(
      base::c(
        "Supply 'specified_N' when the original grid has no selected ",
        "sample size."
      ),
      arg = "specified_N"
    )
  }
  out <- ss_aipe_srmr(design$model, true_cov_matrix %||% design$true_cov_matrix,
    design$width, n,
    assurance = design$assurance,
    distribution = distribution %||% design$distribution, df_t = df_t %||%
      design$df_t,
    conf_level = design$conf_level, G = G %||% design$G, seed = seed,
    progress = progress,
    estimator = estimator %||% design$estimator
  )
  attr(out, "planned_N") <- selected
  out
}
