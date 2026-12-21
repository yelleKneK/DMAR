#' Two-Stage Fit of the Structural Model Among Latent Variables
#'
#' Fits the hypothesized paths to the latent covariance estimates from a
#' simultaneous measurement model. Propagates first-stage uncertainty with
#' the V2/V5 correction of Zhang and Wu or the discrepancy curvature and
#' delta-method standard errors of Lai.
#' The example requires the suggested package \pkg{lavaan}.
#' @param measurement A first-stage, complete, single-group Wishart ML CFA
#'   with marker identification, freely estimated latent covariance matrix,
#'   and raw continuous data. All latent variables enter the structural model.
#' @param structure A lavaan path model for those latent variables.
#'   Include the variances of all exogenous variables.
#' @param covariance Use \code{"normal"} for the expected information
#'   or \code{"sandwich"} for a score-based first-stage covariance.
#' @param conf_level Pointwise interval confidence level, default 0.90.
#' @param method Use \code{"zhang_wu"} for V2/V5 or \code{"lai"} for
#'   the discrepancy-curvature RMSEA and CFI estimator of Lai (2024).
#' @param intervals Logical. Request approximate pointwise intervals
#'   explicitly. The default returns estimates without intervals.
#' @details This targets discrepancies among latent covariances. The
#'   measurement model defines the latent variables. Remap both estimated
#'   moments and their covariance by variable name when path syntax changes
#'   their order. CFI is unavailable if the corrected independence-model
#'   discrepancy is zero. A zero or unstable SRMR Taylor denominator yields
#'   missing SRMR results. Lai's equations 20--28 adjust the fitted target
#'   discrepancy for the curvature of its minimized likelihood, keeping the
#'   unadjusted target when subtraction would give a negative value. CFI
#'   divides the adjusted target by the unadjusted independence discrepancy.
#'   Its standard error uses both unadjusted discrepancy gradients.
#'   The structural target depends on the measurement specification.
#'   Lai's method returns RMSEA and CFI only and uses
#'   untruncated Wald limits for CFI. In a three-factor design with one df
#'   at N = 400, nominal 90% CFI intervals covered .71--.72 with .45
#'   loadings (99 usable of 100) and .84 with .80 loadings (100 of 100).
#'   Zhang and Wu RMSEA coverage was .90--.93. For Lai's method RMSEA
#'   coverage was .80--.82 (weak) and .86--.87 (strong), and CFI
#'   coverage was .77--.80 (weak) and .84--.86 (strong). Small df can
#'   degrade the CFI interval even with normally distributed data.
#' @return A table of point estimates with optional pointwise intervals.
#'   Zhang and Wu report corrected chi-square, RMSEA, CFI and SRMR. Lai
#'   reports RMSEA and CFI. Attributes identify the method and model df.
#' @references Zhang, X., & Wu, H. (2024). Investigating structural model
#'   fit evaluation. \emph{Structural Equation Modeling, 31}, 863--881.
#'   \doi{10.1080/10705511.2024.2350023}
#'   Lai, K. (2024). On the estimation of fit indices for the structural
#'   part of a model. \emph{Structural Equation Modeling, 31}, 1065--1082.
#'   \doi{10.1080/10705511.2024.2371347}
#' @seealso \code{\link{sem_fit_measures}}
#' @examples
#' model <- "a =~ x1+x2+x3; b =~ x4+x5+x6; c =~ x7+x8+x9"
#' f <- lavaan::cfa(model, lavaan::HolzingerSwineford1939,
#'                  likelihood = "wishart")
#' sem_fit_structural(f, "b ~ a; c ~ b; a ~~ a")
#' @export
sem_fit_structural <- function(measurement, structure,
                               covariance = c("normal", "sandwich"),
                               conf_level = 0.90, intervals = FALSE,
                               method = c("zhang_wu", "lai")) {
  opt <- .sem_fit_check(measurement)
  .sem_probability(conf_level, "conf_level")
  if (!missing(covariance)) .dmar_check_method(covariance, "covariance")
  covariance <- match.arg(covariance)
  if (!missing(method)) .dmar_check_method(method, "method")
  method <- match.arg(method)
  if (!is.logical(intervals) || length(intervals) != 1L || is.na(intervals)) {
    .dmar_refuse_argument("Supply one logical value.", arg = "intervals")
  }
  factors <- lavaan::lavNames(measurement, "lv")
  pt <- lavaan::parTable(measurement)
  block <- pt$op == "~~" & pt$lhs %in% factors & pt$rhs %in% factors
  moments <- pt[block, ]
  p <- length(factors)
  n_moments <- p*(p + 1)/2
  if (p < 3L || nrow(moments) != n_moments || any(moments$free <= 0L) ||
        any(pt$op %in% c("~", "<", ">", "==")) ||
        opt$estimator != "ML" || opt$likelihood != "wishart" ||
        opt$h1.information[1L] != "structured" || isTRUE(opt$meanstructure) ||
        lavaan::lavInspect(measurement, "ngroups") != 1L ||
        lavaan::lavInspect(measurement, "nlevels") != 1L ||
        lavaan::lavInspect(measurement, "norig") !=
          lavaan::lavInspect(measurement, "ntotal") ||
        !identical(measurement@Data@data.type, "full") ||
        length(lavaan::lavNames(measurement, "ov.ord")) ||
        isTRUE(opt[[".sampling.weights"]])) {
    .dmar_refuse(c("Use a complete single-group Wishart measurement fit ",
                   "with a freely estimated latent covariance matrix."),
                 "unsupported_model")
  }
  syntax <- lavaan::lavaanify(structure)
  if (!all(syntax$op %in% c("~", "~~")) ||
        !setequal(unique(c(syntax$lhs, syntax$rhs)), factors)) {
    .dmar_refuse_argument("Specify paths among all first-stage factors.",
                          arg = "structure")
  }
  S <- lavaan::lavInspect(measurement, "cov.lv")[factors, factors]
  N <- lavaan::lavInspect(measurement, "ntotal")
  path_fit <- function(model) {
    f <- .lavaan_no_correlation_note(lavaan::sem(
      model, sample.cov = S, sample.nobs = N,
      likelihood = "wishart", fixed.x = FALSE,
      meanstructure = FALSE
    ))
    .sem_fit_check(f)
    f
  }
  target <- path_fit(structure)
  null <- path_fit(paste(factors, "~~", factors, collapse = "\n"))
  V <- lavaan::lavInspect(measurement, "inverted.information.expected")
  if (covariance == "sandwich") {
    if (method == "lai") {
      V <- lavaan::lavInspect(measurement, "inverted.information.observed")
    }
    scores <- lavaan::lavInspect(measurement, "information.first.order")
    V <- V %*% scores %*% V
  }
  # All subsequent matrices use the same lower-triangle ordering as S.
  lower <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)
  key <- function(a, b) pmin(a, b) + p*pmax(a, b)
  ordered <- key(lower[, 1L], lower[, 2L])
  parameter <- match(ordered, key(match(moments$lhs, factors),
                                  match(moments$rhs, factors)))
  Gamma <- V[moments$free[parameter], moments$free[parameter], drop = FALSE]
  unpack <- function(f) {
    ids <- lavaan::lavNames(f, "ov")
    if (!setequal(ids, factors)) {
      .dmar_refuse("The structural model changed the set of variables.",
                   "unsupported_model")
    }
    pos <- match(ids, factors)
    take <- match(ordered, key(pos[lower[, 1L]], pos[lower[, 2L]]))
    D <- lavaan::lavInspect(f, "delta")[take, , drop = FALSE]
    W <- lavaan::lavInspect(f, "h1.information.expected")[take, take]
    H <- D %*% solve(crossprod(D, W %*% D), crossprod(D, W))
    R <- diag(n_moments) - H
    fm <- lavaan::fitMeasures(f, c("df", "fmin", "chisq"))
    df <- unname(fm[["df"]])
    if (df <= 0) {
      .dmar_refuse("The structural model requires positive degrees of freedom.",
                   "unsupported_model")
    }
    scale <- sum((W %*% R)*t(Gamma))/df
    if (!is.finite(scale) || scale <= 0) {
      .dmar_refuse("The structural test correction is not positive.",
                   "computation_failed")
    }
    Sigma <- lavaan::lavInspect(f, "cov.ov")[factors, factors]
    discrepancy <- 2*unname(fm[["fmin"]])
    list(df = df, D = D, R = R, scale = scale,
         chisq = unname(fm[["chisq"]])/scale,
         discrepancy = discrepancy, adj = discrepancy - df*scale/(N - 1),
         Sigma = Sigma)
  }
  a <- unpack(target)
  b <- unpack(null)
  z <- stats::qnorm((1 + conf_level)/2)
  if (method == "lai") {
    out <- .structural_lai(a, b, target, S, Gamma, N, z)
    if (!intervals) out$ci_lower <- out$ci_upper <- NULL
    attr(out, "method") <- list(method = method, covariance = covariance,
                                df = a$df, N = N)
    if (intervals && a$df == 1) {
      note <- paste(
        "At df = 1 and N = 400 with weak measurement, Lai's nominal 90%",
        "RMSEA intervals covered .80 to .82 and CFI intervals .77 to .80."
      )
      attr(out, "analysis_note") <- note
      .dmar_warn(note, "result_qualified")
    }
    return(.as_dmar_tbl(out, conf_level = if (intervals) conf_level else NULL))
  }
  ncp <- .sem_ncp_bounds(a$chisq, a$df, conf_level)
  rmsea <- sqrt(max(0, a$adj)/a$df)
  rmsea_ci <- sqrt(a$scale*unlist(ncp)/((N - 1)*a$df))
  cfi <- cfi_lo <- cfi_hi <- NA_real_
  if (b$adj > 0 && b$discrepancy > 0) {
    cfi <- 1 - max(0, a$adj)/max(b$adj, a$adj)
    D <- lavaan::lav_matrix_duplication(p)
    inv <- chol2inv(chol(S))
    grad <- function(f) crossprod(D, as.vector(chol2inv(chol(f$Sigma)) - inv))
    g <- -grad(a)/b$discrepancy + (a$discrepancy/b$discrepancy^2)*grad(b)
    se <- sqrt(drop(crossprod(g, Gamma %*% g))/N)
    cfi_lo <- max(0, cfi - z*se)
    cfi_hi <- min(1, cfi + z*se)
  }
  sd <- sqrt(outer(diag(S), diag(S))[lower])
  e <- (S - a$Sigma)[lower]/sd
  mse <- sum(e^2)
  Xi <- (a$R %*% Gamma %*% t(a$R))/(N*outer(sd, sd))
  v <- sum(Xi^2) + 2*drop(crossprod(e, Xi %*% e))
  shrink <- if (mse > 0) 1 - v/(4*mse^2) else NA_real_
  srmr <- srmr_lo <- srmr_hi <- NA_real_
  if (is.finite(shrink) && shrink > 0) {
    srmr <- sqrt(max(0, mse - sum(diag(Xi)))/n_moments)/shrink
    se <- sqrt(v/(2*n_moments*mse))/shrink
    srmr_lo <- max(0, srmr - z*se)
    srmr_hi <- srmr + z*se
  }
  out <- data.frame(
    term = c("chi_square", "rmsea", "cfi", "srmr"),
    estimate = c(a$chisq, rmsea, cfi, srmr),
    ci_lower = c(NA_real_, rmsea_ci[1L], cfi_lo, srmr_lo),
    ci_upper = c(NA_real_, rmsea_ci[2L], cfi_hi, srmr_hi)
  )
  if (!intervals) {
    out$ci_lower <- out$ci_upper <- NULL
  }
  note <- paste(
    "Nominal CFI coverage can be poor with small structural df.",
    "At df = 1 and N = 400 it was .71 to .84 in the tested designs."
  )
  if (intervals) {
    attr(out, "analysis_note") <- note
    if (a$df == 1) .dmar_warn(note, "result_qualified")
  }
  attr(out, "structural_test") <- list(
    df = a$df, p_value = stats::pchisq(a$chisq, a$df, lower.tail = FALSE),
    scale = a$scale, baseline_scale = b$scale, covariance = covariance,
    factors = factors, N = N
  )
  .as_dmar_tbl(out, conf_level = if (intervals) conf_level else NULL)
}

# Lai (2024), Equations 17--28. At free saturated latent means the profiled
# discrepancy depends only on covariance. Its curvature includes how the
# optimum of the structural model changes with the fitted covariance.
.structural_lai <- function(a, b, target, S, Gamma, N, z) {
  D <- lavaan::lav_matrix_duplication(nrow(S))
  inv <- chol2inv(chol(S))
  P <- chol2inv(chol(a$Sigma))
  W <- crossprod(D, kronecker(P, P) %*% D)
  cross <- crossprod(a$D, W)
  h <- 2*lavaan::lavInspect(target, "hessian")
  curvature <- crossprod(D, kronecker(inv, inv) %*% D) -
    crossprod(cross, solve(h, cross))
  bias <- sum(curvature*t(Gamma))/(2*N)
  corrected <- a$discrepancy - bias
  # In this paper the fallback is the uncorrected estimate (Eq. 21).
  if (corrected < 0) corrected <- a$discrepancy
  g <- crossprod(D, as.vector(P - inv))
  width <- z*sqrt(drop(crossprod(g, Gamma %*% g))/N)
  cfi <- cfi_lo <- cfi_hi <- NA_real_
  if (b$discrepancy > sqrt(.Machine$double.eps)) {
    cfi <- 1 - corrected/b$discrepancy
    gb <- crossprod(D, as.vector(chol2inv(chol(b$Sigma)) - inv))
    j <- -g/b$discrepancy + (a$discrepancy/b$discrepancy^2)*gb
    half <- z*sqrt(drop(crossprod(j, Gamma %*% j))/N)
    cfi_lo <- cfi - half
    cfi_hi <- cfi + half
  }
  data.frame(
    term = c("rmsea", "cfi"), estimate = c(sqrt(corrected/a$df), cfi),
    ci_lower = c(sqrt(max(0, corrected - width)/a$df), cfi_lo),
    ci_upper = c(sqrt((corrected + width)/a$df), cfi_hi)
  )
}
