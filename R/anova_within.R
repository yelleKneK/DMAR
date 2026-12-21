#' One Way Within-Subjects ANOVA With Sphericity Diagnostics and Corrections
#'
#' Performs the univariate one-way within-subjects \emph{F} test together
#' with Mauchly's test of sphericity and the three standard
#' \eqn{\varepsilon}-corrected \emph{p}-values (Greenhouse--Geisser,
#' Huynh--Feldt, and lower-bound). Returns everything in a single tidy
#' \code{data.frame} so the user can decide which adjustment to report.
#'
#' @param x Either an \eqn{n \times k} numeric matrix or
#'   \code{data.frame} (rows = subjects, columns = repeated measurements);
#'   \emph{or} a long-format \code{data.frame} together with \code{id},
#'   \code{time}, and \code{outcome} column names.
#' @param id Column name in \code{x} identifying the subject when \code{x} is in
#'   long format (\code{NULL} otherwise).
#' @param time Column name in \code{x} identifying the within-subjects factor
#'   level when \code{x} is in long format (\code{NULL} otherwise).
#' @param outcome Column name in \code{x} identifying the dependent variable
#'   when \code{x} is in long format (\code{NULL} otherwise).
#'
#' @return A \code{data.frame} with one row per reported \emph{F} test:
#'   \code{adjustment} (\code{"none"}, \code{"Greenhouse-Geisser"},
#'   \code{"Huynh-Feldt"}, \code{"lower_bound"}), \code{F_value},
#'   \code{df_1}, \code{df_2}, \code{p_value}, and \code{epsilon} (the
#'   correction factor used; \code{NA} for the unadjusted row).
#'   \code{attr(<output>, "mauchly")} contains the row from
#'   \code{\link{mauchly_test}}, and the partial \eqn{\eta^2} is attached
#'   as \code{attr(<output>, "eta_squared_partial")}.
#'
#' @template fitted_table_value
#' @details The unadjusted within-subjects \emph{F} statistic is the same
#'   regardless of sphericity; corrections shrink the numerator and
#'   denominator degrees of freedom by a factor of
#'   \eqn{\hat\varepsilon \in [1/(k - 1),\, 1]}, and the \emph{p}-value is
#'   recomputed against the adjusted reference \emph{F} distribution. When
#'   Mauchly's test rejects, prefer the Huynh--Feldt-corrected \emph{p}-value
#'   (less conservative than Greenhouse--Geisser).
#'
#'   For multi-factor within-subjects designs or mixed designs, fit the
#'   model with \code{stats::aov(... + Error(id/within))} or with
#'   \code{lme4::lmer()} directly.
#'
#'   The residual sum of squares is the sum of the squared residuals of the
#'   additive subjects-by-conditions model. When the scores have
#'   no error variation (every residual of the additive subjects-by-conditions
#'   model within 64 machine epsilons of the largest absolute score, the rule
#'   of \code{\link{icc}}), it is 0: \code{F_value} is \code{Inf}, its
#'   \emph{p}-value is 0 in the unadjusted and lower-bound rows, the
#'   Greenhouse--Geisser and Huynh--Feldt rows are \code{NA} (with
#'   \eqn{k > 2}), the partial \eqn{\eta^2} is 1, and one warning of class
#'   \code{dmar_error_variance_zero} says so. Scores with no variation within
#'   subjects (the same score in every condition) are refused.
#'
#' @references
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge. (See Chapter 11.)
#'
#' @examples
#' # Simulated within-subjects data with no real effect.
#' set.seed(113)
#' Y <- matrix(rnorm(20*4), nrow = 20)
#' anova_within(Y)
#'
#' # Built-in within-subjects example: nlme::Orthodont (distance ~ age).
#' res <- anova_within(nlme::Orthodont,
#'   id = "Subject", time = "age", outcome = "distance"
#' )
#' res
#' attr(res, "mauchly")
#' attr(res, "eta_squared_partial")
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{mauchly_test}}, \code{\link{epsilon_corrections}},
#'   \code{\link[stats]{aov}}
#'
#' @keywords htest design
#'
#' @family within-subjects analysis
#' @family hypothesis tests
#'
#' @export
#' @import stats
anova_within <- function(x, id = NULL, time = NULL, outcome = NULL) {
  Y <- .within_to_matrix(x, id, time, outcome)
  n <- nrow(Y)
  k <- ncol(Y)
  if (n < 2L) {
    .dmar_refuse_argument(
      "At least 2 subjects are required.",
      arg = NULL
    )
  }
  if (k < 2L) {
    .dmar_refuse_argument(
      "At least 2 within-subjects levels are required.",
      arg = NULL
    )
  }

  # Sums of squares decomposition for one-way within-subjects ANOVA.
  grand_mean <- mean(Y)
  cond_means <- colMeans(Y)
  subj_means <- rowMeans(Y)

  # The residual sum of squares is the sum of the squared residuals of the
  # additive model, which is not negative, rather than the total less the
  # other two, which for additive data is a rounding error of either sign.
  # Residuals within rounding error of 0 (.within_zero_error()) make it 0:
  # the F is then infinite, with p-value 0 in the unadjusted and
  # lower-bound rows, and the sphericity estimates are NA.
  zero_error <- .within_zero_error(Y)
  ss_condition <- n*sum((cond_means - grand_mean)^2)
  ss_residual <- if (zero_error) {
    0
  } else {
    sum((Y - outer(subj_means, cond_means, "+") + grand_mean)^2)
  }
  if (zero_error && max(abs(cond_means - grand_mean)) <=
        64*.Machine[["double.eps"]]*max(abs(Y))) {
    .dmar_refuse_argument(c(
      "'x' has no variation within subjects: each subject has the same ",
      "score in every condition, so the condition and residual mean ",
      "squares are both 0 and the F statistic is 0/0."
    ), arg = "x")
  }

  df_condition <- k - 1
  df_residual <- (n - 1)*(k - 1)

  ms_condition <- ss_condition/df_condition
  ms_residual <- ss_residual/df_residual
  F_value <- ms_condition/ms_residual
  partial_eta_sq <- ss_condition/(ss_condition + ss_residual)

  # Sphericity diagnostics and corrections. With no error variation the
  # two functions each warn; anova_within() gives one warning for all.
  if (zero_error) {
    quiet <- function(expr) {
      withCallingHandlers(expr,
        dmar_error_variance_zero = function(w) invokeRestart("muffleWarning")
      )
    }
    mauchly <- quiet(mauchly_test(Y))
    eps_tbl <- quiet(epsilon_corrections(Y))
    .within_zero_error_warning("anova_within", if (k > 2L) {
      c(
        "The F statistic is infinite, with p-value 0 unadjusted and with the ",
        "lower bound epsilon; Mauchly's W and the Greenhouse-Geisser and ",
        "Huynh-Feldt epsilons are 0/0, so they and their rows are NA."
      )
    } else {
      "The F statistic is infinite, with p-value 0 under every adjustment."
    })
  } else {
    mauchly <- mauchly_test(Y)
    eps_tbl <- epsilon_corrections(Y)
  }
  eps_gg <- eps_tbl[["epsilon"]][eps_tbl[["epsilon_method"]] ==
                                   "Greenhouse-Geisser"]
  eps_hf <- eps_tbl[["epsilon"]][eps_tbl[["epsilon_method"]] == "Huynh-Feldt"]
  eps_lb <- eps_tbl[["epsilon"]][eps_tbl[["epsilon_method"]] == "lower_bound"]

  build_row <- function(label, eps) {
    if (is.na(eps)) {
      data.frame(
        adjustment = label, F_value = F_value,
        df_1 = NA_real_, df_2 = NA_real_,
        p_value = NA_real_, epsilon = NA_real_,
        stringsAsFactors = FALSE
      )
    } else {
      d1 <- df_condition*eps
      d2 <- df_residual*eps
      p <- stats::pf(F_value, df1 = d1, df2 = d2, lower.tail = FALSE)
      data.frame(
        adjustment = label, F_value = F_value,
        df_1 = d1, df_2 = d2, p_value = p, epsilon = eps,
        stringsAsFactors = FALSE
      )
    }
  }

  out <- rbind(
    data.frame(
      adjustment = "none",
      F_value = F_value,
      df_1 = df_condition, df_2 = df_residual,
      p_value = stats::pf(F_value,
        df1 = df_condition,
        df2 = df_residual,
        lower.tail = FALSE
      ),
      epsilon = NA_real_,
      stringsAsFactors = FALSE
    ),
    build_row("Greenhouse-Geisser", eps_gg),
    build_row("Huynh-Feldt", eps_hf),
    build_row("lower_bound", eps_lb)
  )
  rownames(out) <- NULL

  attr(out, "mauchly") <- mauchly
  attr(out, "eta_squared_partial") <- partial_eta_sq
  attr(out, "n_subjects") <- n
  attr(out, "n_levels") <- k
  .as_dmar_tbl(out)
}
