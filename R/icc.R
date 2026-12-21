# Internal: type label aliases.
.canonicalize_icc_type <- function(type) {
  alias <- c(
    "1" = "ICC(1,1)", "1k" = "ICC(1,k)", "1,1" = "ICC(1,1)", "1,k" = "ICC(1,k)",
    "2" = "ICC(2,1)", "2k" = "ICC(2,k)", "2,1" = "ICC(2,1)", "2,k" = "ICC(2,k)",
    "3" = "ICC(3,1)", "3k" = "ICC(3,k)", "3,1" = "ICC(3,1)", "3,k" = "ICC(3,k)",
    "ICC(1,1)" = "ICC(1,1)", "ICC(1,k)" = "ICC(1,k)",
    "ICC(2,1)" = "ICC(2,1)", "ICC(2,k)" = "ICC(2,k)",
    "ICC(3,1)" = "ICC(3,1)", "ICC(3,k)" = "ICC(3,k)",
    "all" = "all"
  )
  out <- unname(alias[as.character(type)])
  if (any(is.na(out))) {
    bad <- unique(type[is.na(out)])
    .dmar_refuse_argument(
      c(
        "Unrecognized ICC type(s): ", paste(bad, collapse = ", "),
        ". Valid: 1, 2, 3, 1k, 2k, 3k, ICC(1,1), ..., ICC(3,k), all."
      ),
      arg = NULL
    )
  }
  if (any(out == "all")) {
    out <- c(
      "ICC(1,1)", "ICC(2,1)", "ICC(3,1)",
      "ICC(1,k)", "ICC(2,k)", "ICC(3,k)"
    )
  }
  unique(out)
}


# Internal: ANOVA decomposition for an n x k matrix of ratings.
# Returns the mean squares and degrees of freedom needed for ICC formulas.
#
# Each sum of squares is the sum of its own squared deviations, so none is
# negative. (The total less the other sums of squares leaves, for additive
# ratings, a residual of rounding size and either sign: -1.8e-15 for the
# chapter 11 table 20 ratings of Maxwell, Delaney, and Kelley, which gives
# an F of -6.2e15.) A set of
# deviations is taken as 0 when none is larger than 64 machine epsilons of
# the largest absolute rating, the size of the rounding error in forming
# them; the comparison is with the ratings' own magnitude, so it does not
# change with their units. Ratings with no variation among
# subjects are refused, since no intraclass correlation is defined for
# them. `zero_residual` and `zero_within` record a two-way residual and a
# within-subject variation of 0 (the second implies the first).
.icc_decomposition <- function(x, missing_notes = character()) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x)) {
    .dmar_refuse_argument(c(
      "'x' must be a numeric matrix or data.frame (rows = subjects, ",
      "columns = raters/measurements)."
    ), arg = "x")
  }
  if (anyNA(x)) {
    .dmar_refuse_argument(
      paste(c(
        "Missing values are not supported by icc(); remove or impute first.",
        missing_notes
      ), collapse = " "),
      arg = NULL
    )
  }
  if (any(!is.finite(x))) {
    .dmar_refuse_argument(
      "'x' must hold finite ratings; it holds an infinite value.",
      arg = "x"
    )
  }
  n <- nrow(x)
  k <- ncol(x)
  if (n < 2L || k < 2L) {
    .dmar_refuse_argument(
      "'x' must have at least 2 rows (subjects) and 2 columns (raters).",
      arg = "x"
    )
  }

  grand_mean <- mean(x)
  row_means <- rowMeans(x)
  col_means <- colMeans(x)

  zero_tol <- 64*.Machine[["double.eps"]]*max(abs(x))
  subject_dev <- row_means - grand_mean
  if (max(abs(subject_dev)) <= zero_tol) {
    .dmar_refuse_argument(
      c(
        "'x' has no variation among subjects: every row has the same mean, ",
        "so the between-subjects mean square is 0 and no intraclass ",
        "correlation is defined (each is 0/0 or negative without bound). ",
        "Check that the rows are the subjects and the columns the raters."
      ),
      arg = "x"
    )
  }
  within_dev <- x - row_means
  residual_dev <- within_dev - rep(col_means - grand_mean, each = n)
  zero_within <- max(abs(within_dev)) <= zero_tol
  zero_residual <- zero_within || max(abs(residual_dev)) <= zero_tol

  ss_between_subjects <- k*sum(subject_dev^2)
  ss_between_raters <- n*sum((col_means - grand_mean)^2)
  ss_within_subjects <- if (zero_within) 0 else sum(within_dev^2)
  ss_residual <- if (zero_residual) 0 else sum(residual_dev^2)
  ms_R <- ss_between_subjects/(n - 1L)
  ms_C <- ss_between_raters/(k - 1L)
  ms_E <- ss_residual/((n - 1L)*(k - 1L))
  ms_W <- ss_within_subjects/(n*(k - 1L))

  list(
    n = n, k = k,
    ms_R = ms_R, ms_C = ms_C, ms_E = ms_E, ms_W = ms_W,
    zero_residual = zero_residual, zero_within = zero_within
  )
}


# Internal: the single-measure limit (F - 1) / (F + k - 1) of ICC(1,1) and
# ICC(3,1), which is 1 at an infinite F (an error mean square of 0), where
# the formula itself is Inf / Inf.
.icc_single_limit <- function(F_value, k) {
  if (is.infinite(F_value)) 1 else (F_value - 1)/(F_value + k - 1)
}


# Internal: the warning icc() gives when the error mean square of a type it
# reports is 0, naming the types it applies to.
.icc_zero_error_warning <- function(d, types) {
  two_way <- intersect(types, c(
    "ICC(2,1)", "ICC(2,k)", "ICC(3,1)",
    "ICC(3,k)"
  ))
  one_way <- intersect(types, c("ICC(1,1)", "ICC(1,k)"))
  hit <- c(if (d[["zero_within"]]) one_way, if (d[["zero_residual"]]) two_way)
  if (length(hit) == 0L) {
    return(invisible(NULL))
  }
  what <- if (d[["zero_within"]]) {
    c(
      "every rater gives each subject the same rating, so the ",
      "within-subject and residual mean squares are 0"
    )
  } else {
    c(
      "each rating is the sum of a subject effect and a rater effect, so ",
      "the residual mean square of the two-way model is 0"
    )
  }
  and_list <- function(v) {
    if (length(v) < 3L) {
      paste(v, collapse = " and ")
    } else {
      paste0(paste(v[-length(v)], collapse = ", "), ", and ", v[length(v)])
    }
  }
  agreement <- intersect(hit, c("ICC(2,1)", "ICC(2,k)"))
  consistency <- setdiff(hit, agreement)
  .dmar_warn(
    c(
      "icc(): ", what, ". For ", and_list(hit),
      " the F statistic is infinite and its p-value 0, and each estimate ",
      "and limit is its limit as that mean square goes to 0.",
      if (length(consistency)) {
        c(
          " The interval", if (length(consistency) > 1L) "s", " of ",
          and_list(consistency), if (length(consistency) > 1L) {
            " are"
          } else {
            " is"
          }, " [1, 1]."
        )
      },
      if (length(agreement)) {
        c(
          " The interval", if (length(agreement) > 1L) "s", " of ",
          and_list(agreement), if (length(agreement) > 1L) {
            " use"
          } else {
            " uses"
          }, " k - 1 = ", d[["k"]] - 1, " degrees of freedom for the ",
          "error term, the limit of the approximation of Shrout and Fleiss ",
          "(1979)."
        )
      },
      " The F-based intervals assume an error variance above 0, which ",
      "these ratings cannot estimate."
    ),
    "error_variance_zero",
    types = hit
  )
}


# Internal: compute one ICC type and its F-distribution-based CI. Formulas from
# Shrout & Fleiss (1979), Table 4 (for the F tests) and pages 425--426 (for the
# CIs).
.icc_one_type <- function(d, type, conf_level) {
  alpha <- 1 - conf_level
  n <- d[["n"]]
  k <- d[["k"]]
  ms_R <- d[["ms_R"]]
  ms_C <- d[["ms_C"]]
  ms_E <- d[["ms_E"]]
  ms_W <- d[["ms_W"]]

  switch(type,
    "ICC(1,1)" = {
      value <- (ms_R - ms_W)/(ms_R + (k - 1)*ms_W)
      F_obs <- ms_R/ms_W
      df_1 <- n - 1
      df_2 <- n*(k - 1)
      F_L <- F_obs/.qf_exact(alpha/2, df_1, df_2, lower_tail = FALSE)
      F_U <- F_obs*.qf_exact(alpha/2, df_2, df_1, lower_tail = FALSE)
      lo <- .icc_single_limit(F_L, k)
      hi <- .icc_single_limit(F_U, k)
      p_val <- stats::pf(F_obs, df_1, df_2, lower.tail = FALSE)
    },
    "ICC(1,k)" = {
      value <- (ms_R - ms_W)/ms_R
      F_obs <- ms_R/ms_W
      df_1 <- n - 1
      df_2 <- n*(k - 1)
      F_L <- F_obs/.qf_exact(alpha/2, df_1, df_2, lower_tail = FALSE)
      F_U <- F_obs*.qf_exact(alpha/2, df_2, df_1, lower_tail = FALSE)
      lo <- 1 - 1/F_L
      hi <- 1 - 1/F_U
      p_val <- stats::pf(F_obs, df_1, df_2, lower.tail = FALSE)
    },
    "ICC(2,1)" = {
      value <- (ms_R - ms_E)/
        (ms_R + (k - 1)*ms_E + k*(ms_C - ms_E)/n)
      F_obs <- ms_R/ms_E
      df_1 <- n - 1
      df_2 <- (n - 1)*(k - 1)
      # Shrout & Fleiss (1979) p. 426 formulas for ICC(2,1) CI (asymmetric).
      # With a residual mean square of 0, Fj is infinite and v is its limit
      # as the residual mean square goes to 0, k - 1 (the ratio of the
      # terms in Fj^2). The limits below are then finite and are their
      # limits as well; when the rater mean square is 0 too, both are 1.
      if (ms_E == 0) {
        v <- k - 1
      } else {
        Fj <- ms_C/ms_E
        vn <- (k - 1)*(n - 1)*
          ((k*value*Fj + n*(1 + (k - 1)*value) - k*value)^2)
        vd <- (n - 1)*(k^2)*(value^2)*(Fj^2) +
          (n*(1 + (k - 1)*value) - k*value)^2
        v <- vn/vd
      }
      F_L <- .qf_exact(alpha/2, df_1, v, lower_tail = FALSE)
      F_U <- .qf_exact(alpha/2, v, df_1, lower_tail = FALSE)
      lo <- n*(ms_R - F_L*ms_E)/
        (F_L*(k*ms_C + (k*n - k - n)*ms_E) + n*ms_R)
      hi <- n*(F_U*ms_R - ms_E)/
        (k*ms_C + (k*n - k - n)*ms_E + n*F_U*ms_R)
      p_val <- stats::pf(F_obs, df_1, df_2, lower.tail = FALSE)
    },
    "ICC(2,k)" = {
      icc1 <- .icc_one_type(d, "ICC(2,1)", conf_level)
      single <- icc1[["value"]]
      lo_s <- icc1[["ci_lower"]]
      hi_s <- icc1[["ci_upper"]]
      value <- (k*single)/(1 + (k - 1)*single)
      lo <- (k*lo_s)/(1 + (k - 1)*lo_s)
      hi <- (k*hi_s)/(1 + (k - 1)*hi_s)
      F_obs <- icc1[["F_value"]]
      df_1 <- icc1[["df_1"]]
      df_2 <- icc1[["df_2"]]
      p_val <- icc1[["p_value"]]
    },
    "ICC(3,1)" = {
      value <- (ms_R - ms_E)/(ms_R + (k - 1)*ms_E)
      F_obs <- ms_R/ms_E
      df_1 <- n - 1
      df_2 <- (n - 1)*(k - 1)
      F_L <- F_obs/.qf_exact(alpha/2, df_1, df_2, lower_tail = FALSE)
      F_U <- F_obs*.qf_exact(alpha/2, df_2, df_1, lower_tail = FALSE)
      lo <- .icc_single_limit(F_L, k)
      hi <- .icc_single_limit(F_U, k)
      p_val <- stats::pf(F_obs, df_1, df_2, lower.tail = FALSE)
    },
    "ICC(3,k)" = {
      value <- (ms_R - ms_E)/ms_R
      F_obs <- ms_R/ms_E
      df_1 <- n - 1
      df_2 <- (n - 1)*(k - 1)
      F_L <- F_obs/.qf_exact(alpha/2, df_1, df_2, lower_tail = FALSE)
      F_U <- F_obs*.qf_exact(alpha/2, df_2, df_1, lower_tail = FALSE)
      lo <- 1 - 1/F_L
      hi <- 1 - 1/F_U
      p_val <- stats::pf(F_obs, df_1, df_2, lower.tail = FALSE)
    },
    .dmar_refuse_argument(c("Unknown ICC type: ", type), arg = NULL)
  )

  data.frame(
    type = type,
    value = value,
    ci_lower = lo,
    ci_upper = hi,
    F_value = F_obs,
    df_1 = df_1,
    df_2 = df_2,
    p_value = p_val,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}


#' Intraclass Correlation Coefficients With Confidence Intervals
#'
#' Computes one or more of the six standard intraclass correlation coefficients
#' (ICC) of Shrout and Fleiss (1979) for an \eqn{n \times k} matrix of ratings
#' (rows = subjects, columns = raters/measurements), along with the
#' \emph{F}-distribution-based confidence interval for each.
#'
#' @param x An \eqn{n \times k} numeric matrix or \code{data.frame}: each row
#'   is a subject (target) and each column is a rater (or repeated
#'   measurement). Missing values are not supported; remove or impute first.
#'   SPSS user-defined missing values, which
#'   \code{haven::read_sav(user_na = TRUE)} keeps as values of a
#'   \code{haven_labelled_spss} column, are missing values too (as SPSS
#'   and \pkg{haven}'s \code{is.na()} treat them), so a column carrying
#'   them is refused in the same way rather than analyzed as ratings.
#' @param type Which ICC variant(s) to return. Aliases include \code{"1"},
#'   \code{"2"}, \code{"3"} (single rater versions of types 1, 2, 3) and
#'   \code{"1k"}, \code{"2k"}, \code{"3k"} (average-of-\eqn{k}-raters
#'   versions). The full names \code{"ICC(1,1)"}, \code{"ICC(2,1)"},
#'   \code{"ICC(3,1)"}, \code{"ICC(1,k)"}, \code{"ICC(2,k)"},
#'   \code{"ICC(3,k)"} are also accepted, as is \code{"all"}. Vectors are
#'   accepted; a row is returned for each type.
#' @param conf_level Nominal confidence level for the interval (default
#'   \code{0.95}).
#'   A numeric level must be greater than 0 and less than 1.
#'
#' @return A \code{data.frame} (class \code{\link{dmar_tbl}}) with one row per
#'   requested ICC type and columns \code{type}, \code{value} (point
#'   estimate), \code{ci_lower},
#'   \code{ci_upper}, \code{F_value}, \code{df_1}, \code{df_2}, and
#'   \code{p_value} (for the implicit null \eqn{H_0\!: \mathrm{ICC} = 0}).
#'   \code{F_value} is \code{Inf} and \code{p_value} 0 when the error mean
#'   square is 0 (see Details).
#'
#' @template fitted_table_identity
#' @details The six variants follow Shrout and Fleiss's (1979) classification:
#' \itemize{
#'   \item \code{ICC(1,1)}: one-way random model, single rater. Each subject
#'     is rated by a different (random) rater; appropriate when raters are
#'     not crossed with subjects.
#'   \item \code{ICC(1,k)}: one-way random model, average of \eqn{k} raters.
#'   \item \code{ICC(2,1)}: two-way random model, single rater, absolute
#'     agreement. Subjects \eqn{\times} raters fully crossed; both effects
#'     random.
#'   \item \code{ICC(2,k)}: two-way random model, average of \eqn{k} raters,
#'     absolute agreement.
#'   \item \code{ICC(3,1)}: two-way mixed model, single rater, consistency.
#'     Raters are fixed (the only ones of interest); rates differences in
#'     mean across raters are not penalized.
#'   \item \code{ICC(3,k)}: two-way mixed model, average of \eqn{k} raters,
#'     consistency.
#' }
#' Confidence intervals follow the \emph{F}-distribution-based formulas of
#' Shrout and Fleiss (1979, pp.\ 425--426); the \code{ICC(2,1)} interval uses
#' their asymmetric approximate-\emph{df} formulation.
#'
#' Each sum of squares is formed from its own deviations (the residuals of
#' the additive subjects-by-raters model for the residual, the deviations
#' from each subject's mean for the within-subject term), so none is
#' negative. When the ratings have no error variation, the error mean
#' square of a coefficient is 0: the residual mean square of the two-way
#' model when each rating is the sum of a subject effect and a rater effect,
#' and the within-subject mean square as well when every rater gives each
#' subject the same rating. A set of deviations is taken as 0 when none is
#' larger than 64 machine epsilons of the largest absolute rating, the size
#' of the rounding error in forming them, which does not change with the
#' units of the ratings. The coefficients that rest on that mean
#' square are then reported at their limits as it goes to 0, with a
#' warning of class \code{dmar_error_variance_zero} that names them:
#' the \emph{F} statistic is \code{Inf} and its \emph{p}-value 0, the
#' consistency coefficients (and, with identical ratings, the one-way
#' coefficients) are 1 with the interval [1, 1], and the absolute-agreement
#' coefficients \code{ICC(2,1)} and \code{ICC(2,k)} keep the penalty for
#' differences among the raters' means, with Shrout and Fleiss's
#' approximate degrees of freedom at their limit, \eqn{k - 1}. The
#' intervals assume an error variance above 0, which such ratings cannot
#' estimate, so the warning says so. Ratings with no variation among
#' subjects (every row with the same mean) define no intraclass correlation
#' and are refused.
#'
#' @references
#' Shrout, P. E., & Fleiss, J. L. (1979). Intraclass correlations: Uses in
#'   assessing rater reliability. \emph{Psychological Bulletin, 86}(2),
#'   420--428.
#'
#' McGraw, K. O., & Wong, S. P. (1996). Forming inferences about some
#'   intraclass correlation coefficients. \emph{Psychological Methods, 1}(1),
#'   30--46. \doi{10.1037/1082-989X.1.1.30}
#'
#' @examples
#' # Shrout & Fleiss (1979), Table 1: 4 raters, 6 targets.
#' shrout_fleiss <- matrix(
#'   c(
#'     9, 2, 5, 8,
#'     6, 1, 3, 2,
#'     8, 4, 6, 8,
#'     7, 1, 2, 6,
#'     10, 5, 6, 9,
#'     6, 2, 4, 7
#'   ),
#'   nrow = 6, byrow = TRUE,
#'   dimnames = list(
#'     paste0("Target_", 1:6),
#'     paste0("Judge_", 1:4)
#'   )
#' )
#'
#' icc(shrout_fleiss, type = "all")
#'
#' # Just the two-way mixed-model single-rater consistency ICC:
#' icc(shrout_fleiss, type = "ICC(3,1)")
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{ci_r}}, \code{\link{descriptives}}
#'
#' @keywords htest multivariate
#'
#' @family reliability
#'
#' @export
#' @import stats
icc <- function(x, type = "ICC(2,1)", conf_level = 0.95) {
  qualify <- .dmar_notes()
  .dmar_check_conf_level(conf_level)
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
        conf_level <= 0 || conf_level >= 1) {
    .dmar_refuse_argument(
      "'conf_level' must be a single number in (0, 1).",
      arg = "conf_level"
    )
  }
  types <- .canonicalize_icc_type(type)
  # SPSS user-defined missing values are missing (.relia_declared_missing()),
  # which the decomposition then refuses.
  x <- .relia_declared_missing(x, note = qualify)
  d <- .icc_decomposition(x, missing_notes = qualify())

  .icc_zero_error_warning(d, types)
  rows <- lapply(types, function(t) .icc_one_type(d, t, conf_level))
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  result <- .as_dmar_tbl(out, conf_level = conf_level)
  .dmar_add_notes(result, qualify())
}
