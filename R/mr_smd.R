#' Minimum Risk Point Estimation of the Population Standardized Mean Difference
#'
#' @description
#' A function for the sequential estimation of the standardized mean
#' difference with minimum risk. The function implements the procedure of
#' Chattopadhyay and Kelley (2017), which considers study cost and the
#' accuracy of the estimated standardized mean difference together.
#' \code{mr_smd} assumes normally distributed data, equal sample sizes in
#' the two groups, and an equal cost of sampling per observation in each
#' group.
#'
#' @param A The structural cost divided by the square of \code{epsilon}: the
#'   price one is willing to pay for a maximum allowable difference of
#'   \code{epsilon} between the estimate of the standardized mean difference and
#'   its parameter, a single positive number. Give either \code{A} or both
#'   \code{structural_cost} and \code{epsilon}.
#' @param structural_cost The structural cost of what one is willing to pay in a
#'   study, a single positive number.
#' @param epsilon The maximum desired difference between the estimated
#'   standardized mean difference and the population value, a single positive
#'   number.
#' @param d The current estimate of the standardized mean difference, a single
#'   finite number. It is needed when \code{pilot = FALSE}.
#' @param n_per_group One whole number for equal group sizes or two
#'   whole numbers in group order, each at least 2.
#' @param sampling_cost One positive cost per observation for both groups
#'   or two positive costs in group order.
#' @param design The published stopping rule. The default, \code{"auto"},
#'   uses the equal-cost rule for one cost or two equal costs and the
#'   group-cost rule otherwise. With equal costs one may explicitly
#'   select \code{"group_cost"} to use that rule's finite-sample
#'   correction and pilot. The two rules differ at equal costs. The
#'   equal-cost rule treats costs within the square root of machine
#'   precision, relative to their maximum, as the smaller common cost.
#'   Explicit \code{"group_cost"} uses both supplied costs as given.
#' @param output \code{"table"} returns the fitted table. With
#'   \code{"numeric"}, return its named numbers and decision attributes
#'   directly, without constructing the fitted table.
#' @param pilot \code{TRUE} to plan the pilot sample size per group, or
#'   \code{FALSE} (the default) to evaluate the risk function and the stopping
#'   rule at the current sample size.
#' @param m0 The smallest pilot sample size per group allowed: a whole number of
#'   at least 4 (the default).
#' @param gamma The exponent \eqn{\gamma} of the correction term
#'   \eqn{n^{-\gamma}}{n^(-gamma)} in the stopping rule, which keeps sampling
#'   from stopping too early: a single number strictly between 0 and 1/2.
#'   Chattopadhyay and Kelley (2017) take \eqn{0 < \gamma < 1/2} and suggest .49
#'   for practical purposes, the default.
#'
#' @details
#' Chattopadhyay and Kelley (2017) estimate the population standardized
#' mean difference sequentially, minimizing a risk function that adds the
#' mean square error of the estimator, weighted by \code{A}, to the total
#' sampling cost. With \eqn{n} observations per group and
#' \eqn{V_n^2 = 2 + d^2/4}, sampling stops at the first \eqn{n} for which
#' \eqn{n \ge \sqrt{A / (2c)}\,(V_n + n^{-\gamma})}{n >= sqrt(A / (2c)) (V_n +
#' n^(-gamma))}, where \eqn{c} is
#' \code{sampling_cost}. With \code{pilot = FALSE} the function evaluates
#' that risk and the stopping rule at the current sample size; with
#' \code{pilot = TRUE} it returns the pilot sample size per group,
#' \eqn{\max(m_0, \lceil (A / (2c))^{1/(2 + 2\gamma)} \rceil)}{max(m0,
#' ceiling((A / (2c))^(1 / (2 + 2 gamma))))}.
#' A formula value that is itself a whole number is that number, although
#' R can compute it a little above (with \eqn{A = 1{,}000{,}000}{A = 1,000,000},
#' \eqn{c = 5}, and \eqn{\gamma = .25} it is 100, not 101; see
#' \code{\link{mr_cv}}).
#' See Kelley and
#' Rausch (2006) for additional information on the standardized mean
#' difference.
#'
#' With group-specific costs the approximate risk is Equation 17:
#' \eqn{A(1/n_1 + 1/n_2 + d^2/[2(n_1+n_2)]) + c_1n_1+c_2n_2}.
#' For the less costly group with current size \eqn{n}, set
#' \eqn{r=(1+(c_2-c_1)n^2/A)^{-1/2}}. The criterion for that group is
#' \eqn{\sqrt{A/c_1}(\sqrt{1+d^2/[2(1+r)^2]}+n^{-\gamma})}.
#' The squared denominator follows from differentiating Equation 17
#' (Equation 41, p. 113). Equations 18 and 42 print the first power.
#' Equations 20 and 21 determine the pilot and the paired size of the
#' more costly group. With equal costs but unequal sizes, the equal-cost
#' stopping rule compares both sizes with the criterion for the smaller
#' group and evaluates the risk at both actual sizes. Group-cost checks
#' and unequal-size checks include \code{required_n_1}, \code{required_n_2},
#' \code{next_n_1} and \code{next_n_2}. These give the integer targets
#' and the sizes for one more sequential check. The latter equal the
#' current sizes once the rule is satisfied. Two-cost pilot requests give
#' \code{pilot_n_1} and \code{pilot_n_2}. Group order follows the inputs.
#'
#' @return
#' With the default table output, a \code{\link{dmar_tbl}} with columns
#' \code{term} and \code{value}. For equal costs and equal group sizes,
#' with \code{pilot = FALSE}, the rows are
#' \item{risk}{The estimated risk at the current sample size,
#'   \eqn{A V_n^2 / n + 2cn}{A V_n^2 / n + 2 c n}.}
#' \item{n_1}{Sample size for group 1 (the input \code{n_per_group}).}
#' \item{n_2}{Sample size for group 2 (the input \code{n_per_group}).}
#' \item{d}{The input estimate of the standardized mean difference.}
#' The attribute \code{is_satisfied} is \code{TRUE} when the stopping rule
#' is satisfied, so that sampling can stop, and the attribute
#' \code{criterion} holds
#' \eqn{\sqrt{A / (2c)}\,(V_n + n^{-\gamma})}{sqrt(A / (2c)) (V_n +
#' n^(-gamma))},
#' the value that the sample size per group is compared with. The decision
#' is printed under the table: whether the stopping rule is met, the two
#' numbers compared, and whether to stop or to collect another observation
#' in each group. With \code{pilot = TRUE} the single row is
#' \code{pilot_n_per_group} (see Note). For group-specific costs or
#' unequal sizes, the additional rows are described in Details and the
#' criterion attribute holds the two integer sample-size targets. With
#' \code{output = "numeric"}, the result is a named vector with the same
#' numbers and decision attributes.
#'
#' @template fitted_table_identity
#' @references
#' Chattopadhyay, B., & Kelley, K. (2016). Estimation of the coefficient of
#'   variation with minimum risk: A sequential method for minimizing
#'   sampling error and study cost.
#'   \emph{Multivariate Behavioral Research, 51}(5), 627--648.
#'   \doi{10.1080/00273171.2016.1203279}
#'
#' Chattopadhyay, B., & Kelley, K. (2017). Estimating the standardized mean
#'   difference with minimum risk: Maximizing accuracy and minimizing cost
#'   with sequential estimation.
#'   \emph{Psychological Methods, 22}(1), 94--113. \doi{10.1037/met0000089}
#'
#' Kelley, K., Darku, F. B., & Chattopadhyay, B. (2018). Accuracy in
#'   parameter estimation for a general class of effect sizes: A
#'   sequential approach. \emph{Psychological Methods, 23}(2), 226--243.
#'   \doi{10.1037/met0000127}
#'
#' Kelley, K., & Rausch, J. R. (2006). Sample size planning for the
#'   standardized mean difference: Accuracy in parameter estimation via narrow
#'   confidence intervals.
#'   \emph{Psychological Methods, 11}(4), 363--385.
#'   \doi{10.1037/1082-989X.11.4.363}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge.
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @note
#' When \code{pilot=TRUE} the function returns one row,
#' \code{pilot_n_per_group}: the size of the pilot sample \emph{per group}
#' that should be used (thus, the total sample size is twice the pilot sample
#' size).
#'
#' @seealso
#' \code{\link{ci_smd}}, \code{\link{mr_cv}}
#'
#' @examples
#' # To obtain pilot sample size in a situation in which A=10000. Note that 'A'
#' # is
#' # 'structural_cost' divided by the square of 'epsilon'.
#'
#' # From Chattopadhyay and Kelley (2017)
#' mr_smd(pilot = TRUE, A = 10000, sampling_cost = 2.4, gamma = 0.49)
#'
#' High.SLS <- c(11, 7, 22, 13, 6, 9, 11, 16, 12, 17, 14, 8, 16)
#' Low.SLS <- c(3, 6, 10, 8, 14, 5, 12, 10, 6, 8, 13, 5, 9)
#'
#' mr_smd(
#'   d = 1.021484, n_per_group = 13, A = 10000, sampling_cost = 2.40,
#'   gamma = 0.49
#' )
#'
#' # Or, using the smd() function:
#' mr_smd(
#'   d = smd(group_1 = High.SLS, group_2 = Low.SLS)[1, 2], n_per_group = 13,
#'   A = 10000,
#'   sampling_cost = 2.40, gamma = 0.49
#' )
#'
#' # Here, for this situation, the stopping rule is satisfied:
#' mr_smd(
#'   d = 1.00, n_per_group = 75, A = 10000, sampling_cost = 2.40,
#'   gamma = 0.49
#' )
#'
#' @keywords design misc htest
#'
#' @export


mr_smd <- function(
  A, structural_cost, epsilon, d, n_per_group, sampling_cost,
  pilot = FALSE, m0 = 4L, gamma = 0.49,
  design = c("auto", "equal_cost", "group_cost"),
  output = c("table", "numeric")
) {
  .dmar_check_numbers(
    "mr_smd", c("A", "structural_cost", "epsilon", "gamma"),
    required = c("A", "structural_cost", "epsilon", "gamma")
  )
  .dmar_check_flag(pilot, "pilot")
  A <- .mr_resolve_A(A, structural_cost, epsilon,
    given = c(
      A = !missing(A),
      structural_cost = !missing(structural_cost),
      epsilon = !missing(epsilon)
    )
  )
  if (missing(sampling_cost)) {
    .dmar_refuse_argument(
      c(
        "'sampling_cost' must be given: the cost of collecting one more ",
        "observation, a single positive finite number. The stopping rule and ",
        "the pilot sample size both divide 'A' by twice its value."
      ),
      arg = "sampling_cost"
    )
  }
  design <- match.arg(design)
  output <- match.arg(output)
  if (!is.numeric(sampling_cost) || !is.null(dim(sampling_cost)) ||
        !length(sampling_cost) %in% 1:2) {
    .dmar_refuse_argument(
      "'sampling_cost' must give one cost or one cost for each group.",
      arg = "sampling_cost"
    )
  }
  for (cost in sampling_cost) {
    .mr_check_positive(cost, "sampling_cost",
                       "the cost of collecting one more observation")
  }
  costs <- rep_len(as.double(sampling_cost), 2L)
  if (design != "group_cost" &&
        abs(diff(costs)) <= sqrt(.Machine$double.eps)*max(costs)) {
    costs[] <- min(costs)
  }
  equal <- costs[1L] == costs[2L]
  group_cost <- design == "group_cost" || (design == "auto" && !equal)
  if (design == "equal_cost" && !equal) {
    .dmar_refuse_argument("The equal-cost design needs equal sampling costs.",
                          arg = c("design", "sampling_cost"))
  }
  .mr_check_gamma(gamma, paste0(
    "The stopping rule is defined for an exponent in that open interval ",
    "(Chattopadhyay & Kelley, 2017, Equation 15)."
  ))
  m0 <- .dmar_check_count(m0, "m0", min = 4L, reason = paste0(
    "The procedure takes a pilot sample of at least 4 per group ",
    "(Chattopadhyay & Kelley, 2017, Equation 14)."
  ))
  .mr_check_ratio(A, min(costs))
  if (pilot) {
    if (group_cost) {
      low <- which.min(costs)
      difference <- abs(diff(costs))
      m <- .mr_pilot_size((A/costs[low])^(1/(2 + 2*gamma)), m0)
      sizes <- numeric(2L)
      sizes[low] <- m
      sizes[3L - low] <- max(m0, .mr_smd_companion(m, A, difference))
      value <- c(pilot_n_1 = sizes[1L], pilot_n_2 = sizes[2L])
    } else {
      value <- c(pilot_n_per_group = .mr_pilot_size(
        (A/(2*costs[1L]))^(1/(2 + 2*gamma)), m0
      ))
    }
    if (output == "numeric") return(value)
    out <- data.frame(term = names(value), value = unname(value))
    return(.as_dmar_tbl(out, subclass = "dmar_mr"))
  }

  if (missing(d)) {
    .dmar_refuse_argument(c(
      "'d' must be given when 'pilot' is FALSE: the current estimate of the ",
      "standardized mean difference, from which the stopping rule is ",
      "evaluated. For the pilot sample size, which needs no data, set ",
      "pilot = TRUE."
    ), arg = "d")
  }
  if (!(is.numeric(d) && length(d) == 1L && is.finite(d))) {
    .dmar_refuse_argument(
      c(
        "'d' must be a single finite number; ", .dmar_given(d), ". It is the ",
        "current estimate of the standardized mean difference."
      ),
      arg = "d", value = d
    )
  }
  if (missing(n_per_group)) {
    .dmar_refuse_argument(
      c(
        "'n_per_group' must be given when 'pilot' is FALSE: the number of ",
        "observations collected so far in each of the two groups."
      ),
      arg = "n_per_group"
    )
  }
  if (!is.numeric(n_per_group) || !is.null(dim(n_per_group)) ||
        !length(n_per_group) %in% 1:2) {
    .dmar_refuse(
      "'n_per_group' must give one sample size or a size for each group.",
      "count_invalid", arg = "n_per_group", min = 2L
    )
  }
  sizes <- as.double(vapply(rep_len(n_per_group, 2L), .dmar_check_count,
                            integer(1L), arg = "n_per_group", min = 2L,
                            reason = "Both groups need at least two scores."))
  d <- as.double(d)
  A <- as.double(A)
  gamma <- as.double(gamma)
  n <- min(sizes)
  extended <- group_cost || sizes[1L] != sizes[2L]
  if (group_cost) {
    low <- if (equal) which.min(sizes) else which.min(costs)
    high <- 3L - low
    difference <- abs(diff(costs))
    scale <- sqrt(A/costs[low])
    n <- sizes[low]
    ratio <- if (difference == 0) {
      1
    } else {
      x <- n/(sqrt(A)/sqrt(difference))
      1/sqrt(1 + x^2)
    }
    criterion <- scale*(sqrt(1 + d^2/(2*(1 + ratio)^2)) + n^(-gamma))
    if (!is.finite(criterion)) {
      .dmar_refuse("The SMD stopping criterion exceeds numeric range.",
                   "numeric_range", quantity = "criterion")
    }
    target <- numeric(2L)
    target[low] <- ceiling(criterion)
    target[high] <- .mr_smd_companion(max(n, target[low]), A, difference)
    met <- all(sizes >= target)
    next_sizes <- sizes
    if (!met) {
      paired_now <- .mr_smd_companion(n, A, difference)
      next_low <- n + as.integer(sizes[high] >= paired_now)
      next_sizes[low] <- next_low
      next_sizes[high] <- max(sizes[high],
                              .mr_smd_companion(next_low, A, difference))
    }
  } else {
    criterion <- sqrt(A/(2*costs[1L]))*(sqrt(2 + d^2/4) + n^(-gamma))
    met <- n >= criterion
    if (extended) {
      target <- rep(ceiling(criterion), 2L)
      next_sizes <- if (met) sizes else pmax(sizes, n + 1)
    }
  }

  risk <- if (equal && sizes[1L] == sizes[2L]) {
    A*(2 + d^2/4)/n + 2*costs[1L]*n
  } else {
    A*(1/sizes[1L] + 1/sizes[2L] + d^2/(2*sum(sizes))) + sum(costs*sizes)
  }
  if (!is.finite(risk) || !is.finite(criterion)) {
    .dmar_refuse("The risk or stopping criterion exceeds numeric range.",
                 "numeric_range", quantity = "minimum-risk SMD")
  }
  values <- c(risk = risk, n_1 = sizes[1L], n_2 = sizes[2L], d = d)
  if (extended) {
    values <- c(values, required_n_1 = target[1L], required_n_2 = target[2L],
                next_n_1 = next_sizes[1L], next_n_2 = next_sizes[2L])
  }
  out <- if (output == "numeric") {
    values
  } else {
    data.frame(term = names(values), value = unname(values))
  }
  attr(out, "is_satisfied") <- met
  attr(out, "criterion") <- if (extended) target else criterion
  if (output == "numeric") return(out)
  .as_dmar_tbl(out, subclass = "dmar_mr")
}
