# Critical value(s) for the standard normal distribution
#' Critical Values of the Standard Normal Distribution
#'
#' @param alpha_level Type I error rate (i.e., the false positive rate).
#' @param alternative The type of alternative hypothesis of interest.
#' @param alpha_lower The error rate on the lower (negative) side of the
#'   distribution.
#' @param alpha_upper The error rate on the upper (positive) side of the
#'   distribution.
#' @inheritParams cv_f verbose
#'
#' @return Returns the critical value(s), based on the input specifications, in
#' a output style.
#'
#' @template fitted_table_value
#' @examples
#' # A basic call for finding critical values with equal area in the two tails.
#' cv_z(alpha_level = 0.05)
#'
#' # A basic call for a single-sided confidence interval (for "a greater than"
#' # alternative hypothesis)
#' cv_z(alpha_level = 0.05, alternative = "greater")
#'
#' # A single-sided confidence interval (for "a greater than" alternative
#' # hypothesis); simple output.
#' cv_z(alpha_lower = 0, alpha_upper = 0.05, verbose = FALSE)
#'
#' # For a nonsymmetric 95% confidence interval.
#' cv_z(alpha_lower = 0.01, alpha_upper = 0.04)
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @family critical values
#'
#' @export
#' @import stats

cv_z <- function(
  alpha_level, alternative = "not_equal", alpha_lower,
  alpha_upper, verbose = TRUE
) {
  .dmar_check_flag(verbose, "verbose")
  if (!missing(alpha_level)) .dmar_check_alpha_level(alpha_level)
  if (missing(alpha_level) && missing(alpha_lower) && missing(alpha_upper)) {
    .dmar_refuse_argument(
      base::c(
        "You must specify either 'alpha_level' or 'alpha_lower' and ",
        "'alpha_upper'."
      ),
      arg = c("alpha_level", "alpha_lower", "alpha_upper")
    )
  }

  if (missing(alpha_level)) alpha_level <- NULL
  if (missing(alpha_lower)) alpha_lower <- NULL
  if (missing(alpha_upper)) alpha_upper <- NULL


  if (!is.null(alpha_level)) {
    if (!is.null(alpha_lower)) {
      .dmar_refuse_argument(
        base::c(
          "You have specified both 'alpha_level' and 'alpha_lower'; only ",
          "use one approach."
        ),
        arg = c("alpha_level", "alpha_lower")
      )
    }
    if (!is.null(alpha_upper)) {
      .dmar_refuse_argument(
        base::c(
          "You have specified both 'alpha_level' and 'alpha_upper'; only ",
          "use one approach."
        ),
        arg = c("alpha_level", "alpha_upper")
      )
    }
    if (alpha_level <= 0 || alpha_level >= 1) {
      .dmar_refuse_argument(
        "Specify 'alpha_level' to be greater than zero and less than 1.",
        arg = "alpha_level"
      )
    }

    if (tolower(alternative) %in% c(
      "greater than", "greater-than", "greater",
      "greater.than", "gt", "g", ">", ">="
    )) {
      alpha_lower <- 0
      alpha_upper <- alpha_level
    }

    if (tolower(alternative) %in% c(
      "less than", "less-than", "less", "lesser",
      "less.than", "lt", "l", "<", "<="
    )) {
      alpha_lower <- alpha_level
      alpha_upper <- 0
    }

    if (tolower(alternative) %in% c(
      "ne", "not equal", "two.sided", "two sided",
      "two-sided", "!=", "not_equal"
    )) {
      alpha_lower <- alpha_upper <- alpha_level/2
    }
  }

  if (is.null(alpha_level)) {
    if (is.null(alpha_lower)) {
      .dmar_refuse_argument(
        base::c(
          "With 'alpha_level=NULL' you need to specify 'alpha_lower' ",
          "(and alpha_upper)"
        ),
        arg = "alpha_lower"
      )
    }
    if (is.null(alpha_upper)) {
      .dmar_refuse_argument(
        base::c(
          "With 'alpha_level=NULL' you need to specify 'alpha_upper' ",
          "(and alpha_lower)"
        ),
        arg = "alpha_upper"
      )
    }
  }

  if (alpha_lower < 0 || alpha_lower >= 0.5) {
    .dmar_refuse_argument(
      base::c(
        "Specify 'alpha_lower' to be greater than or equal to zero but ",
        "less than .50"
      ),
      arg = "alpha_lower"
    )
  }
  if (alpha_upper < 0 || alpha_upper >= 0.5) {
    .dmar_refuse_argument(
      base::c(
        "Specify 'alpha_upper' to be greater than or equal to zero but ",
        "less than .50."
      ),
      arg = "alpha_upper"
    )
  }

  # Outputs
  term <- c("lower_cv", "upper_cv")
  value <- qnorm(p = c(alpha_lower, 1 - alpha_upper))
  area_less <- c(pnorm(value[1], lower.tail = TRUE), pnorm(value[2],
    lower.tail = TRUE
  ))
  area_greater <- c(pnorm(value[1], lower.tail = FALSE), pnorm(value[2],
    lower.tail = FALSE
  ))

  if (verbose == TRUE) {
    return(.as_dmar_tbl(data.frame(term, value, area_less, area_greater)))
  }
  if (verbose == FALSE) {
    .as_dmar_tbl(data.frame(term, value))
  }
}
