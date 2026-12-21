#' Responder Analysis: Who Cleared the Threshold, by Group
#'
#' Reports the proportion of each group whose outcome reaches a meaningful
#' threshold (a minimal clinically important difference, a remission cut,
#' a mastery criterion), a clinical and behavioral endpoint that a mean
#' difference does not show. For each group the function reports the
#' responder count and proportion with a Wilson confidence interval; with
#' exactly two groups it
#' adds the risk difference with the Newcombe (1998) score-based hybrid
#' interval and the number needed to treat with its confidence set; and
#' across any number of groups it reports the omnibus chi square test of
#' equal responder proportions. An optional \code{sweep} repeats the
#' analysis over a grid of thresholds, making explicit how conclusions
#' depend on where the line is drawn, disclosing the threshold dependence
#' that any single-threshold claim leaves implicit.
#'
#' @param x Numeric vector of outcomes (for example, change scores).
#' @param group Group labels, one per observation (coerced to factor; the
#'   first level is the reference for the two-group difference). An
#'   observation with a missing outcome or a missing label is removed, and
#'   a level left with no observation is dropped.
#' @param threshold The cut defining response: a single number, fixed
#'   before the data are seen (see \emph{Assumptions}).
#' @param direction \code{"ge"} (default): a responder has
#'   \code{x >= threshold}; \code{"le"}: \code{x <= threshold} (for
#'   outcomes where lower is better). An outcome exactly at the threshold
#'   is a responder under either direction.
#' @param conf_level Nominal confidence level for all intervals. Defaults to
#'   0.95.
#'   A numeric level must be greater than 0 and less than 1.
#' @param sweep Optional numeric vector of additional thresholds; the
#'   analysis is repeated at each and stacked with a leading
#'   \code{threshold} column. \code{threshold} comes first, then the
#'   values of \code{sweep} in the order given, each distinct value once.
#'
#' @details
#' \strong{What is estimated.} For each group, the proportion of its
#' population whose outcome is at or beyond the threshold, \eqn{\pi_g}.
#' With two groups, the difference of the two proportions,
#' \eqn{\Delta = \pi_2 - \pi_1} (second level of \code{group} minus the
#' first), and the number needed to treat, \eqn{1/|\Delta|}: the number of
#' people who would have to be moved from the first condition to the
#' second for one more of them, on average, to be a responder. This is the
#' number needed to treat of evidence based medicine, a function of two
#' response proportions at a stated threshold. It is not the quantity
#' \code{\link{nnt_from_smd}} returns, which is computed from a
#' standardized mean difference under a normal model, involves no
#' threshold, and is smaller for a positive effect (see \emph{Which NNT
#' this is} on that page).
#'
#' \strong{Assumptions.} The observations are independent, and with two
#' groups the groups are independent of each other (two arms of a
#' randomized trial, not two occasions for the same people; for paired
#' proportions see \code{\link{ci_proportion_paired}}). The threshold is
#' fixed in advance. Every interval and the test condition on the
#' threshold as a known constant, so a threshold chosen after the data are
#' seen, for instance the one at which the difference is largest, makes
#' the stated confidence level and the \emph{p}-value wrong, and no
#' adjustment is made for it here. \code{sweep} describes how the result
#' depends on the threshold; it is not a search, and the rows of a sweep
#' are not adjusted for one another.
#'
#' \strong{The interval for each proportion.} With \eqn{r} responders
#' among \eqn{n}, \eqn{p = r/n}, and \eqn{z} the \eqn{1 - \alpha/2}
#' quantile of the standard normal distribution, the Wilson score limits
#' are
#' \deqn{\frac{p + z^2/(2n) \mp z \sqrt{p(1 - p)/n + z^2/(4n^2)}}{1 + z^2/n},}
#' the same limits \code{\link{ci_proportion}} returns. They lie inside
#' [0, 1] for every count, the counts 0 and \eqn{n} included, where the
#' limit at the boundary is exactly 0 or 1 (and can be computed as a number
#' within about \eqn{10^{-16}} of it).
#'
#' \strong{The interval for the difference.} The two-group risk
#' difference uses Newcombe's method 10: the difference interval is
#' assembled from the two Wilson limits, which keeps it inside [-1, 1] and
#' well behaved at boundary counts. With \eqn{(l_1, u_1)} and
#' \eqn{(l_2, u_2)} the Wilson limits of the first and second group and
#' \eqn{d = p_2 - p_1}, the limits computed are
#' \deqn{d - \sqrt{(p_2 - l_2)^2 + (u_1 - p_1)^2} \quad \mbox{and} \quad
#'       d + \sqrt{(u_2 - p_2)^2 + (p_1 - l_1)^2}.}
#'
#' \strong{The number needed to treat and its confidence set.} The
#' \code{nnt} row holds \eqn{1/|d|}, an absolute value; the direction is
#' the sign of the \code{difference} row. Its limits come from the limits
#' of the difference, and what they are depends on where zero falls:
#' \itemize{
#'   \item Zero outside the interval for the difference: the reciprocals
#'     of the two limits, in absolute value, are the limits of the number
#'     needed to treat, the smaller in \code{ci_lower} and the larger in
#'     \code{ci_upper}.
#'   \item Zero inside the interval: a difference of zero is a number
#'     needed to treat of infinity, so the confidence set is every value
#'     at least as large as the reciprocal of one limit in one direction,
#'     together with every value at least as large as the reciprocal of
#'     the other limit in the other direction. These are two intervals that
#'     meet at infinity (Altman, 1998), which one lower and one upper limit
#'     cannot hold, so the two limits of the \code{nnt} row are \code{NA}.
#' }
#' In both cases the set is recorded in the \code{nnt_confidence_set}
#' attribute on the signed scale \eqn{1/\Delta}, where a negative value
#' means that the first group responds more often, and when it is two
#' intervals a line under the table states it, as
#' \code{\link{nnt_from_smd}} does. The set has the coverage of the
#' interval for the difference, because it is the image of that interval
#' under the reciprocal.
#'
#' \strong{The omnibus test.} Pearson's chi square test of equal responder
#' proportions across the groups, without a continuity correction
#' (\code{\link[stats]{chisq.test}} with \code{correct = FALSE}), on the
#' number of groups minus 1 degrees of freedom. With two groups it tests
#' \eqn{\Delta = 0}. It and the Newcombe interval are different
#' constructions and can disagree near the boundary of significance.
#'
#' \strong{Edge cases.}
#' \itemize{
#'   \item Equal observed proportions: the difference is 0, the \code{nnt}
#'     row is \code{Inf}, its limits are \code{NA}, and the confidence set
#'     is two intervals.
#'   \item No responder, or only responders, in one group: the Wilson
#'     limits stay inside [0, 1] and every row is reported. With none in
#'     one group and all in the other the difference is 1 or \eqn{-1} and
#'     the number needed to treat is 1.
#'   \item No responder, or only responders, in every group: the
#'     proportions and their limits are reported, the difference is 0, and
#'     the chi square statistic is 0/0, so \code{chi_square} and
#'     \code{p_value} are \code{NaN}.
#'   \item A group with one observation: its Wilson interval is reported
#'     (for one responder of one at the 95 percent level, 0.207 to 1), and
#'     so is everything built from it. The chi square approximation is
#'     poor with expected counts this small; no warning is given.
#'   \item Outcomes equal to the threshold count as responders under both
#'     directions, so the counts under \code{"ge"} and \code{"le"} sum to
#'     more than the group size when there are such ties.
#'   \item Missing values in \code{x} or \code{group} are removed before
#'     anything is counted. Fewer than two groups after that is an error,
#'     as are fewer than four values in \code{x}.
#'   \item More than two groups: one row per group and the
#'     \code{omnibus} row. There is no \code{difference} or \code{nnt}
#'     row and no \code{nnt_confidence_set} attribute.
#' }
#'
#' \strong{A worked example.} In the first example below, 30 of 60
#' control participants and 35 of 60 treated participants gained at least
#' 10 points. The responder proportions are 0.500 (95 percent Wilson
#' interval 0.377 to 0.623) and 0.583 (0.457 to 0.699). The difference is
#' 0.083, with the Newcombe interval \eqn{-0.093} to 0.252. The number
#' needed to treat is 1/0.083 = 12. Because the interval for the
#' difference includes zero, the \code{nnt} row has no limits; the
#' confidence set is the two intervals whose finite ends are the
#' reciprocals of the limits of the difference,
#' \eqn{1/(-0.093) = -10.8} and \eqn{1/0.252 = 3.97}: a number needed to
#' treat of 3.97 or more in favor of treatment, or of 10.8 or more in
#' favor of control. The chi square statistic is 0.839 on 1 degree of
#' freedom, \emph{p} = 0.360. The second example repeats the analysis at
#' thresholds of 5 and 15: at 5 the difference is 0.183 (0.026 to 0.330),
#' its interval excludes zero, and the number needed to treat is 5.45
#' with limits 3.03 and 37.98; at 15 the difference is 0.067 and its
#' interval includes zero again. One trial thus gives three different
#' answers at three thresholds, which is the reason to fix the threshold
#' first and to show the sweep.
#'
#' \strong{What the threshold costs.} Dichotomizing an outcome
#' discards information. For two variables that are bivariate normal,
#' MacCallum, Zhang, Preacher, and Rucker (2002, pp. 24 to 26) show that
#' splitting one of them at its mean multiplies their correlation by 0.798
#' and their squared correlation by 0.637, which for a test of zero
#' correlation is about the same as discarding 36 percent of the sample,
#' and that the loss grows as the split moves away from the mean. A
#' responder threshold is such a split of the outcome. A responder
#' analysis therefore complements, and never replaces, the analysis of
#' the continuous outcome (Maxwell, Delaney, & Kelley, 2027).
#'
#' @return A tidy wide \code{data.frame} (class \code{dmar_responder}, a
#'   \code{\link{dmar_tbl}}) with columns \code{group}, \code{n},
#'   \code{responders}, \code{estimate}, \code{ci_lower},
#'   \code{ci_upper}, \code{chi_square}, \code{df}, and
#'   \code{p_value}, and these rows:
#'   \itemize{
#'     \item One row per group, named by its level: the group size
#'       \code{n}, the number of \code{responders}, the responder
#'       proportion in \code{estimate}, and its Wilson limits. The three
#'       test columns are \code{NA}.
#'     \item \code{difference} (two groups only): the second proportion
#'       minus the first in \code{estimate}, with the Newcombe limits.
#'       \code{n}, \code{responders}, and the test columns are \code{NA}.
#'     \item \code{nnt} (two groups only): \eqn{1/|d|} in
#'       \code{estimate} (\code{Inf} when the difference is 0), with its
#'       limits when the interval for the difference excludes zero and
#'       \code{NA} limits otherwise. The other columns are \code{NA}.
#'     \item \code{omnibus}: \code{chi_square}, \code{df}, and
#'       \code{p_value} of the test of equal proportions. The other
#'       columns are \code{NA}.
#'   }
#'   When \code{sweep} is supplied, the same table is stacked per threshold
#'   with a leading \code{threshold} column.
#'
#'   With two groups the result carries two attributes. \code{nnt_set} is
#'   \code{"interval"} or \code{"two_intervals"}, one value per threshold.
#'   \code{nnt_confidence_set} is a \code{data.frame} with columns
#'   \code{lower} and \code{upper} (preceded by \code{threshold} under
#'   \code{sweep}) and one row per interval of the set, on the signed
#'   scale \eqn{1/\Delta}: one row, (\code{1 / ci_upper},
#'   \code{1 / ci_lower}) of the \code{difference} row, for
#'   \code{"interval"}; and for \code{"two_intervals"} the rows
#'   (\code{-Inf}, \code{1 / ci_lower}) and (\code{1 / ci_upper},
#'   \code{Inf}). For two intervals a line printed under the table states
#'   the set, and names each side by the group that responds more often
#'   there, from the \code{group_labels} attribute (the two levels of
#'   \code{group}, in order). The confidence level is stored in the
#'   \code{conf_level} attribute. For an NNT row, \code{tidy()} preserves
#'   the magnitude in \code{estimate} and carries the signed reciprocal in
#'   \code{nnt_signed}. The outer limits on the signed scale are
#'   \code{nnt_set_lower} and \code{nnt_set_upper}. For a union of two
#'   intervals, \code{confidence_set} identifies the form and
#'   \code{excluded_lower} and \code{excluded_upper} bound its open gap.
#'   Use \code{results_sentence(x, term = "nnt")} to report the signed NNT.
#'   For a threshold sweep, select one NNT row from \code{tidy(x)}.
#'
#' @template fitted_table_identity
#' @references
#' Altman, D. G. (1998). Confidence intervals for the number needed to
#'   treat. \emph{BMJ, 317}(7168), 1309--1312. \doi{10.1136/bmj.317.7168.1309}
#'
#' MacCallum, R. C., Zhang, S., Preacher, K. J., & Rucker, D. D. (2002).
#'   On the practice of dichotomization of quantitative variables.
#'   \emph{Psychological Methods, 7}(1), 19--40.
#'   \doi{10.1037/1082-989X.7.1.19}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027). \emph{Designing
#'   experiments and analyzing data: A model comparison perspective}
#'   (4th ed.). Routledge.
#'
#' Newcombe, R. G. (1998). Interval estimation for the difference between
#'   independent proportions: Comparison of eleven methods.
#'   \emph{Statistics in Medicine, 17}(8), 873--890.
#'   \doi{10.1002/(SICI)1097-0258(19980430)17:8<873::AID-SIM779>3.0.CO;2-I}
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{ci_proportion}} for the per-group interval;
#'   \code{\link{nnt_from_smd}} for the model-based route to the number
#'   needed to treat from a standardized mean difference;
#'   \code{\link{cliff_delta}} and \code{\link{proportion_of_superiority}}
#'   for dominance-style effect sizes on the continuous outcome.
#'
#' @family effect size estimates
#'
#' @keywords htest design
#'
#' @examples
#' # A two-arm trial: change scores, response defined as a gain of 10+.
#' # The interval for the difference includes zero, so the NNT row has no
#' # limits and the line under the table gives the two intervals.
#' set.seed(113)
#' change <- c(rnorm(60, 8, 9), rnorm(60, 13, 9))
#' arm <- rep(c("control", "treatment"), each = 60)
#' res <- responder_analysis(change, arm, threshold = 10)
#' res
#' attr(res, "nnt_confidence_set")
#'
#' # How threshold-dependent is that conclusion?
#' responder_analysis(change, arm, threshold = 10, sweep = c(5, 15))
#'
#' @export
#' @importFrom stats chisq.test qnorm
responder_analysis <- function(x, group, threshold,
                               direction = c("ge", "le"),
                               conf_level = 0.95, sweep = NULL) {
  if (!missing(direction)) {
    .dmar_check_method(direction, "direction")
  }
  direction <- match.arg(direction)
  if (!is.numeric(x) || length(x) < 4L) {
    .dmar_refuse_argument(
      "'x' must be a numeric vector with at least 4 observations.",
      arg = "x"
    )
  }
  if (length(group) != length(x)) {
    .dmar_refuse_argument(
      "'group' must have one label per observation.",
      arg = "group"
    )
  }
  if (!is.numeric(threshold) || length(threshold) != 1L || is.na(threshold)) {
    .dmar_refuse_argument(
      "'threshold' must be a single number.",
      arg = "threshold"
    )
  }
  if (!is.null(sweep) && (!is.numeric(sweep) || anyNA(sweep))) {
    .dmar_refuse_argument(
      "'sweep' must be a numeric vector of thresholds.",
      arg = "sweep"
    )
  }
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
        is.na(conf_level) || conf_level <= 0 || conf_level >= 1) {
    .dmar_refuse_argument(
      "'conf_level' must be a single number in (0, 1).",
      arg = "conf_level"
    )
  }
  ok <- !is.na(x) & !is.na(group)
  x <- x[ok]
  g <- droplevels(factor(group[ok]))
  if (nlevels(g) < 2L) {
    .dmar_refuse_argument(c(
      "'group' must have at least two groups after removing missing ",
      "values."
    ), arg = "group")
  }

  one_threshold <- function(thr) {
    resp <- if (direction == "ge") x >= thr else x <= thr
    n_g <- tapply(resp, g, length)
    r_g <- tapply(resp, g, sum)
    p_g <- r_g/n_g
    z <- qnorm((1 - conf_level)/2, lower.tail = FALSE)
    wilson <- function(r, n) {
      p <- r/n
      den <- 1 + (z^2)/n
      ctr <- (p + (z^2)/(2*n))/den
      hw <- z*sqrt(p*(1 - p)/n + (z^2)/(4*(n^2)))/den
      c(ctr - hw, ctr + hw)
    }
    lims <- t(vapply(
      seq_along(n_g), function(i) wilson(r_g[i], n_g[i]),
      numeric(2)
    ))
    out <- data.frame(
      group = names(n_g),
      n = as.numeric(n_g),
      responders = as.numeric(r_g),
      estimate = as.numeric(p_g),
      ci_lower = lims[, 1],
      ci_upper = lims[, 2],
      chi_square = NA_real_,
      df = NA_real_,
      p_value = NA_real_,
      stringsAsFactors = FALSE
    )

    if (nlevels(g) == 2L) {
      d <- p_g[2] - p_g[1]
      l1 <- wilson(r_g[1], n_g[1])
      l2 <- wilson(r_g[2], n_g[2])
      limits <- .newcombe_bounds(p_g[2], p_g[1], l2[1], l2[2], l1[1], l1[2])
      lo <- limits$lower
      hi <- limits$upper
      out <- rbind(out, data.frame(
        group = "difference", n = NA_real_, responders = NA_real_,
        estimate = as.numeric(d), ci_lower = lo, ci_upper = hi,
        chi_square = NA_real_, df = NA_real_, p_value = NA_real_,
        stringsAsFactors = FALSE
      ))
      excl0 <- lo > 0 || hi < 0
      # The confidence set for the NNT on the signed scale 1 / difference,
      # the image of [lo, hi] under the reciprocal: one interval when zero
      # is outside, two that meet at infinity when it is not (Altman,
      # 1998). A limit of exactly zero leaves its side at infinity.
      lo_d <- unname(lo)
      hi_d <- unname(hi)
      set <- .nnt_intervals(lo_d, hi_d)
      # The established reporting schema keeps a row at either infinity
      # even when one reciprocal limit is a singleton at that infinity.
      if (lo_d == 0 || hi_d == 0) {
        set <- data.frame(
          lower = c(-Inf, if (hi_d > 0) 1/hi_d else Inf),
          upper = c(if (lo_d < 0) 1/lo_d else -Inf, Inf)
        )
      }
      attr(out, "nnt_set") <- if (excl0) "interval" else "two_intervals"
      attr(out, "nnt_confidence_set") <- set
      out <- rbind(out, data.frame(
        group = "nnt", n = NA_real_, responders = NA_real_,
        estimate = 1/abs(d),
        ci_lower = if (excl0) 1/max(abs(lo), abs(hi)) else NA_real_,
        ci_upper = if (excl0) 1/min(abs(lo), abs(hi)) else NA_real_,
        chi_square = NA_real_, df = NA_real_, p_value = NA_real_,
        stringsAsFactors = FALSE
      ))
    }

    tab <- table(g, factor(resp, levels = c(FALSE, TRUE)))
    om <- suppressWarnings(stats::chisq.test(tab, correct = FALSE))
    res <- rbind(out, data.frame(
      group = "omnibus", n = NA_real_, responders = NA_real_,
      estimate = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
      chi_square = unname(om[["statistic"]]), df = unname(om[["parameter"]]),
      p_value = om[["p.value"]], stringsAsFactors = FALSE
    ))
    list(
      table = res, nnt_set = attr(out, "nnt_set"),
      nnt_confidence_set = attr(out, "nnt_confidence_set")
    )
  }

  if (is.null(sweep)) {
    one <- one_threshold(threshold)
    res <- one[["table"]]
    nnt_set <- one[["nnt_set"]]
    nnt_confidence_set <- one[["nnt_confidence_set"]]
  } else {
    thr_all <- unique(c(threshold, sweep))
    each <- lapply(thr_all, one_threshold)
    res <- do.call(rbind, lapply(seq_along(thr_all), function(i) {
      cbind(threshold = thr_all[i], each[[i]][["table"]])
    }))
    rownames(res) <- NULL
    nnt_set <- unlist(lapply(each, `[[`, "nnt_set"))
    nnt_confidence_set <- do.call(rbind, lapply(
      seq_along(thr_all),
      function(i) {
        set <- each[[i]][["nnt_confidence_set"]]
        if (is.null(set)) NULL else cbind(threshold = thr_all[i], set)
      }
    ))
  }
  res <- .as_dmar_tbl(res,
    conf_level = conf_level,
    subclass = "dmar_responder"
  )
  if (!is.null(nnt_set)) {
    attr(res, "nnt_set") <- nnt_set
    rownames(nnt_confidence_set) <- NULL
    attr(res, "nnt_confidence_set") <- nnt_confidence_set
    attr(res, "group_labels") <- levels(g)
  }
  .dmar_seal_result(res)
}

# The confidence set for the NNT when it is two intervals, in a line under
# the table, at the console and in a knitted report alike (see
# .dmar_tbl_footer() in R/dmar_output_helpers.R), as nnt_from_smd() states
# its own. Nothing is added for a single interval, whose limits the nnt
# row already shows. The set is on the signed scale 1 / difference, so
# each side is labeled with the group that responds more often there.
#' @exportS3Method .dmar_tbl_footer dmar_responder
#' @noRd
.dmar_tbl_footer.dmar_responder <- function(x, ...) {
  .dmar_footer_add(NextMethod(), .responder_footer_line(x, ...), "nnt_set")
}

# The line itself, broken for the console (a knitted report reads the break
# as a space), with the finite ends to `digits` decimal places. Under
# `sweep` there is one line of intervals for each threshold whose interval
# for the difference includes zero.
.responder_footer_line <- function(x, digits = getOption("dmar.digits", 3L),
                                   ...) {
  .responder_nnt_fields(x)
  kind <- attr(x, "nnt_set", exact = TRUE)
  set <- attr(x, "nnt_confidence_set", exact = TRUE)
  labels <- attr(x, "group_labels", exact = TRUE)
  two <- which(kind == "two_intervals")
  if (!length(two) || !is.data.frame(set) || length(labels) != 2L) {
    return(NULL)
  }
  swept <- "threshold" %in% names(set)
  thresholds <- if (swept) unique(set[["threshold"]]) else NA_real_
  if (length(thresholds) != length(kind)) {
    return(NULL)
  }
  pieces <- vapply(two, function(i) {
    rows <- if (swept) {
      set[set[["threshold"]] == thresholds[i], , drop = FALSE]
    } else {
      set
    }
    if (nrow(rows) != 2L) {
      return(NA_character_)
    }
    sprintf(
      base::paste0(
        "%sNNT <= %s (%s responds more often) or NNT >= %s (%s responds ",
        "more often)"
      ),
      if (swept) {
        sprintf(
          "at threshold %s, ",
          format(thresholds[i], trim = TRUE)
        )
      } else {
        ""
      },
      .dmar_fixed_text(rows[["upper"]][1L], digits), labels[1L],
      .dmar_fixed_text(rows[["lower"]][2L], digits), labels[2L]
    )
  }, character(1))
  if (anyNA(pieces)) {
    return(NULL)
  }
  paste0(
    "The interval for the difference includes 0, so the confidence ",
    "set for the NNT, on the signed scale 1 / difference, is two ",
    "intervals",
    if (swept) {
      sprintf(
        " at %d of the %d thresholds", length(two),
        length(kind)
      )
    } else {
      ""
    },
    ":\n", paste(pieces, collapse = ";\n"),
    ", joined at infinity (Altman, 1998)"
  )
}

# Match each set to its threshold and confirm its bounds against the
# interval for the difference at that threshold. Separate computed rows
# from group proportions even if a group is named "difference" or "nnt".
.responder_nnt_fields <- function(x) {
  needed <- c("group", "n", "estimate", "ci_lower", "ci_upper")
  if (!all(needed %in% names(x))) {
    .dmar_refuse(
      "The responder result is missing group or interval columns.",
      "result_invalid"
    )
  }
  kind <- attr(x, "nnt_set", exact = TRUE)
  set <- attr(x, "nnt_confidence_set", exact = TRUE)
  labels <- attr(x, "group_labels", exact = TRUE)
  groups <- unique(x[["group"]][!is.na(x[["n"]])])
  if (length(groups) > 2L && is.null(kind) && is.null(set)) {
    return(NULL)
  }
  if (length(groups) != 2L || !setequal(groups, labels) ||
        length(labels) != 2L || !is.data.frame(set)) {
    .dmar_refuse(
      "The NNT result needs both groups and its confidence set.",
      "result_invalid"
    )
  }
  swept <- "threshold" %in% names(x)
  if (swept != ("threshold" %in% names(set))) {
    .dmar_refuse(
      "The NNT confidence set is missing its threshold keys.",
      "result_invalid"
    )
  }
  thresholds <- if (swept) unique(set[["threshold"]]) else 0
  if (length(thresholds) != length(kind) ||
        (swept && !setequal(thresholds, x[["threshold"]]))) {
    .dmar_refuse(
      "Each responder threshold needs its own NNT confidence set.",
      "result_invalid"
    )
  }
  rows <- lapply(seq_along(thresholds), function(i) {
    at <- if (swept) x[["threshold"]] == thresholds[i] else TRUE
    derived <- at & is.na(x[["n"]])
    difference <- which(derived & x[["group"]] == "difference")
    nnt <- which(derived & x[["group"]] == "nnt")
    if (length(difference) != 1L || length(nnt) != 1L) {
      .dmar_refuse(
        "Keep one difference and one NNT row per threshold.",
        "result_invalid"
      )
    }
    pieces <- if (swept) set[set[["threshold"]] == thresholds[i], ] else set
    fields <- .nnt_set_fields(
      1/x[["estimate"]][difference], x[["ci_lower"]][difference],
      x[["ci_upper"]][difference], kind[i], pieces,
      touch_splits = TRUE
    )
    observed <- c(x[["ci_lower"]][nnt], x[["ci_upper"]][nnt])
    expected <- if (kind[i] == "interval") {
      sort(abs(c(fields[["nnt_set_lower"]], fields[["nnt_set_upper"]])))
    } else {
      c(NA_real_, NA_real_)
    }
    if (!identical(observed, expected) ||
          !identical(x[["estimate"]][nnt], abs(fields[["nnt_signed"]]))) {
      .dmar_refuse(
        "The NNT magnitude disagrees with the risk difference.",
        "result_invalid"
      )
    }
    cbind(row = nnt, fields)
  })
  do.call(rbind, rows)
}

#' @rdname dmar_tidiers
#' @importFrom generics tidy
#' @exportS3Method generics::tidy
tidy.dmar_responder <- function(x, ...) {
  out <- NextMethod()
  fields <- .responder_nnt_fields(x)
  if (!is.null(fields)) {
    index <- match(seq_len(nrow(x)), fields[["row"]])
    for (name in setdiff(names(fields), "row")) {
      out[[name]] <- fields[[name]][index]
    }
  }
  out
}
