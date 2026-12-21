# O'Brien's test for homogeneity of variance.
#' O'Brien's Test for Homogeneity of Variance
#'
#' Tests the null hypothesis that two or more groups have equal population
#' variances using O'Brien's (1981) procedure: each observation is transformed
#' into a quantity whose expected value equals the group's variance, and a
#' one-way analysis of variance is then run on those transformed values.
#' Bartlett's test assumes normally distributed data and is very sensitive
#' to departures from normality; because O'Brien's test applies the
#' ordinary ANOVA \emph{F} test to the transformed scores, it is robust to
#' violations of normality (Maxwell, Delaney, & Kelley, 2027, Section
#' 3.10.3).
#'
#' @param x Either a numeric vector of observations (in which case \code{group}
#'   must also be supplied), or a two-sided formula of the form
#'   \code{y ~ group}, in which case \code{data} is consulted for the variables.
#' @param group A grouping vector or factor of the same length as \code{x}; used
#'   only when \code{x} is a numeric vector.
#' @param data An optional \code{data.frame} containing the variables named in
#'   the formula.
#' @param na_action Function specifying how missing values are handled
#'   (default \code{\link[stats]{na.omit}}).
#'
#' @return A one-row \code{data.frame} with columns \code{statistic} (the
#'   \emph{F}-value from the ANOVA on the transformed scores), \code{df_1},
#'   \code{df_2}, \code{p_value}, \code{n_groups}, \code{N} (the total sample
#'   size), and
#'   \code{method}.
#'
#' @template fitted_table_value
#' @details Following O'Brien (1981) and the version given in Abdi (2007),
#' each observation \eqn{Y_{ij}} (the \eqn{j}th observation in group \eqn{i},
#' with size \eqn{n_i} and sample variance \eqn{s_i^2}) is transformed to
#' \deqn{r_{ij} = \frac{(n_i - 1.5)\, n_i\, (Y_{ij} - \bar{Y}_i)^2 - 0.5\,
#' s_i^2\, (n_i - 1)}{(n_i - 1)(n_i - 2)}.}
#' The mean of the \eqn{r_{ij}} within group \eqn{i} equals \eqn{s_i^2}, so a
#' one-way ANOVA on the \eqn{r_{ij}} tests
#' \eqn{H_0\!: \sigma_1^2 = \cdots = \sigma_k^2}.
#' Each group must have at least three observations for the transformation
#' to be defined.
#'
#' When the group sizes are very unequal (the largest four or more times
#' the smallest), O'Brien recommends a Welch-type ANOVA of the transformed
#' scores (Maxwell, Delaney, & Kelley, 2027, Section 3.10.3); this function
#' runs the ordinary one-way ANOVA.
#'
#' @references
#' Abdi, H. (2007). O'Brien's test for homogeneity of variance. In N. J.
#' Salkind (Ed.), \emph{Encyclopedia of measurement and statistics}. Sage.
#'
#' Hunter, I. M. L. (1964). \emph{Memory}. London: Penguin.
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge. (See Chapter 3 on testing the homogeneity of
#'   variance assumption.)
#'
#' O'Brien, R. G. (1981). A simple test for variance effects in experimental
#' designs. \emph{Psychological Bulletin, 89}(3), 570--574.
#'
#' @examples
#' # Hunter's (1964) "one-is-a-bun" peg-word memory experiment, as discussed
#' # by Abdi (2007). Sixty-four participants were assigned to a control group
#' # (no mnemonic instruction) or an experimental group (peg-word mnemonic).
#' # The score is the number of word pairs (out of 10) recalled. Abdi (2007,
#' # Table 6) reports F = 1.29 (df = 1, 62) for the O'Brien test of equal
#' # variances, p = .260 as computed here; the experimental group's apparent
#' # ceiling effect does not produce statistically detectable variance
#' # heterogeneity.
#' hunter_1964 <- data.frame(
#'   group = factor(
#'     c(rep("Control", 32), rep("Experimental", 32)),
#'     levels = c("Control", "Experimental")
#'   ),
#'   recall = c(
#'     # Control group (n = 32):
#'     5, 5, 5, 5, 5,
#'     6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6,
#'     7, 7, 7, 7, 7, 7, 7, 7, 7,
#'     8, 8, 8,
#'     9, 9,
#'     10, 10,
#'     # Experimental group (n = 32):
#'     6,
#'     7, 7,
#'     8, 8, 8, 8,
#'     9, 9, 9, 9, 9, 9, 9, 9, 9,
#'     10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10, 10
#'   )
#' )
#' obrien_test(recall ~ group, data = hunter_1964)
#'
#' # Comparison against Bartlett's test on the same data.
#' bartlett.test(recall ~ group, data = hunter_1964)
#'
#' # Vector / grouping-variable interface, on DMAR's depression_bdi data.
#' # The wait list variance is about twice the SSRI variance, but with ten
#' # observations per group the test does not reject equal variances.
#' obrien_test(depression_bdi$bdi_post, depression_bdi$condition)
#'
#' @seealso \code{\link[stats]{bartlett.test}}, \code{\link[stats]{var.test}}
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @keywords htest
#'
#' @family hypothesis tests
#'
#' @export
#' @import stats

obrien_test <- function(
  x, group = NULL, data = NULL,
  na_action = stats::na.omit
) {
  frame <- .variance_group_data(x, group, data, na_action)
  y_vec <- frame$response
  g_vec <- frame$group
  k <- nlevels(g_vec)

  group_n <- as.integer(table(g_vec))
  if (any(group_n < 3L)) {
    .dmar_refuse_argument(
      base::c(
        "Every group must contain at least 3 observations for O'Brien's ",
        "transformation."
      ),
      arg = NULL
    )
  }

  # Each transformed score involves squared responses, and the subsequent
  # ANOVA squares the transformed scores again. A common change of units
  # cancels from its F ratio. Keep ordinary inputs on their original scale.
  magnitude <- max(abs(y_vec))
  if (magnitude > 2^200 || (magnitude > 0 && magnitude < 2^-200)) {
    y_vec <- y_vec/2^min(1023, floor(log2(magnitude)))
  }
  group_means <- as.numeric(tapply(y_vec, g_vec, mean))
  group_vars <- as.numeric(tapply(y_vec, g_vec, stats::var))

  # O'Brien (1981) / Abdi (2007) transformation, vectorized over observations.
  idx <- as.integer(g_vec)
  n_i <- group_n[idx]
  ybar_i <- group_means[idx]
  s2_i <- group_vars[idx]
  numer <- (n_i - 1.5)*n_i*((y_vec - ybar_i)^2) - 0.5*s2_i*(n_i - 1)
  denom <- (n_i - 1)*(n_i - 2)
  # The model formula reads r_ij from this frame.
  # nolint start: object_usage_linter.
  r_ij <- numer/denom
  # nolint end

  # One way ANOVA on the transformed scores.
  fit <- stats::aov(r_ij ~ g_vec)
  tbl <- stats::anova(fit)
  F_stat <- tbl[1, "F value"]
  df_1 <- tbl[1, "Df"]
  df_2 <- tbl["Residuals", "Df"]
  p_value <- tbl[1, "Pr(>F)"]

  out <- data.frame(
    statistic = F_stat,
    df_1 = df_1,
    df_2 = df_2,
    p_value = p_value,
    n_groups = k,
    N = length(y_vec),
    method = "O'Brien's test for homogeneity of variance",
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  .as_dmar_tbl(out)
}
