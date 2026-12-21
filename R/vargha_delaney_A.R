#' Vargha and Delaney's \emph{A} (Stochastic-Superiority Effect Size)
#'
#' Takes two independent samples of scores that can be ordered and returns
#' Vargha and Delaney's (2000) \emph{A}, the probability that a randomly
#' drawn observation from the first population exceeds a randomly drawn
#' observation from the second (a tie counting one half), with its standard
#' error, a confidence interval, and a test of \eqn{A = 1/2}. The statistic
#' uses only the order of the observations, so it needs no assumption of
#' normality or of equal variances and suits ordinal and skewed outcomes.
#'
#' @param x Either a numeric or logical vector of observations from group
#'   1, an ordered factor, or a two-sided formula of the form
#'   \code{outcome ~ group} (in which case \code{data} must be supplied and
#'   the grouping variable must have exactly two observed levels; its first
#'   level is group 1). Two ordered factors must have the same levels in
#'   the same order. An unordered factor and a character vector are
#'   refused; see \emph{What is refused, and why}.
#' @param y Observations from group 2, of the same kind as \code{x}. Ignored
#'   when \code{x} is a formula.
#' @param roc Logical. Set to \code{TRUE} when group 1 supplies events,
#'   group 2 supplies nonevents, and higher scores predict the event. The
#'   \code{roc_counts} attribute then reports the event and nonevent counts,
#'   concordant, discordant and tied pairs. Fewer than ten events triggers a
#'   qualification about high-AUC, sparse-event designs.
#' @param data Optional data frame containing the variables named in the
#'   formula \code{x}.
#' @param conf_level Nominal confidence level for a symmetric interval (default
#'   \code{0.95}).
#'   A numeric level must be greater than 0 and less than 1.
#' @param ci_method Either \code{"logit"} (default; Wald interval on the
#'   logit of \emph{A} with back-transformation, which keeps the limits
#'   inside (0, 1)) or \code{"wald"} (untransformed Wald on the original
#'   scale, clipped to [0, 1]).
#' @param test Reference distribution of the test of \eqn{A = 1/2}.
#'   \code{"t"} (default) refers \eqn{(\hat A - 1/2)/\mathrm{SE}} to
#'   Student's \emph{t} with Satterthwaite degrees of freedom, the test of
#'   Brunner and Munzel (2000). \code{"permutation"} refers the same
#'   statistic to its distribution over reassignments of the scores to the
#'   two groups (a studentized permutation test; Neubert and Brunner,
#'   2007). \code{"z"} refers it to the standard normal distribution. See
#'   \emph{The test}.
#' @param exact Logical. If \code{NULL} (default), the permutation test
#'   enumerates every reassignment when \code{choose(n_1 + n_2, n_1)} is at
#'   most 50,000 and samples reassignments otherwise. If \code{TRUE},
#'   enumeration is forced (refused above 1,000,000 reassignments). If
#'   \code{FALSE}, random reassignments are forced. Used only when
#'   \code{test = "permutation"}.
#' @param R Number of permutation replicates when
#'   \code{test = "permutation"}. Each replicate randomly reassigns the
#'   observed scores to groups of the original sizes. Supply a positive
#'   whole number. The default is \code{10000L}.
#'   Omit \code{R} for an exact test or an analytical reference.
#'   Set \code{exact = FALSE} to sample even for a small design.
#' @param seed Optional integer seed for the randomly drawn reassignments.
#'   Default \code{NULL}, under which the reassignments are drawn from, and
#'   advance, the current random number stream; supply an integer for
#'   reproducibility. When a seed is supplied the RNG state in place before
#'   the call is restored on exit. Used only when
#'   \code{test = "permutation"}.
#'
#' @return A one-row \code{data.frame} (classes
#'   \code{dmar_vargha_delaney_A} and \code{\link{dmar_tbl}}) with these
#'   columns,
#'   in this order:
#'   \describe{
#'   \item{\code{A}}{The estimate \eqn{\hat A}.}
#'   \item{\code{se}}{Its standard error, the square root of the placement
#'     variance of DeLong, DeLong, and Clarke-Pearson (1988); 0 when the
#'     estimated variance is 0.}
#'   \item{\code{ci_lower}, \code{ci_upper}}{The confidence limits at
#'     \code{conf_level}, formed as \code{ci_method} says. Both equal
#'     \code{A} when the estimated variance is 0, and are then not a
#'     confidence interval.}
#'   \item{\code{test_statistic}}{The test statistic
#'     \eqn{W = (\hat A - 1/2)/\mathrm{SE}}, the same under each choice of
#'     \code{test}; the \code{test} column names the distribution it is
#'     referred to. The column has this one name under all three tests.
#'     \code{NA} when the estimated variance is 0, except under
#'     \code{test = "permutation"}, where it is \code{Inf} or \code{-Inf}
#'     for completely separated groups and 0 when every score is equal.}
#'   \item{\code{p_value}}{The two-sided \emph{p}-value of \eqn{A = 1/2}
#'     (stochastic equality) from the reference distribution named in
#'     \code{test}. \code{NA} when the estimated variance is 0, except under
#'     \code{test = "permutation"}.}
#'   \item{\code{n_1}, \code{n_2}}{The numbers of non-missing observations
#'     in the two groups.}
#'   \item{\code{ci_method}}{The interval method used.}
#'   \item{\code{df}}{The Satterthwaite degrees of freedom under
#'     \code{test = "t"}; \code{NA} under the other two tests and when the
#'     estimated variance is 0.}
#'   \item{\code{test}}{The reference distribution used: \code{"t"},
#'     \code{"permutation"}, or \code{"z"}.}
#'   }
#'   The table carries these attributes: \code{conf_level}, which the
#'   console prints beneath the table and \code{\link{results_sentence}}
#'   reports; \code{n_missing},
#'   the numbers of missing values removed from the two groups, as
#'   \code{c(group_1 = , group_2 = )}; \code{interval_degenerate}, present
#'   only when the estimated variance is 0, with the value
#'   \code{"complete_separation"} or \code{"no_variation"}; and
#'   \code{resampling}, present only under \code{test = "permutation"}, a
#'   list with \code{exact} (whether every reassignment was enumerated),
#'   \code{n_arrangements} (\code{choose(n_1 + n_2, n_1)}), and
#'   \code{n_resamples_used} (the number of reassignments compared). The
#'   \code{tidy()} and \code{glance()} verbs (see
#'   \code{\link{dmar_tidiers}}) give the row in their column convention,
#'   with \code{df} and \code{test} after \code{p_value} and a logical
#'   column \code{interval_degenerate}.
#'
#' @template fitted_table_identity
#' @details
#' \strong{Estimand and interval.} For independent observations \eqn{X}
#' from the first population and \eqn{Y} from the second,
#' \deqn{A = \Pr(X > Y) + \tfrac{1}{2}\,\Pr(X = Y).}
#' The sampling units are the \eqn{n_1 + n_2} individuals, each observed
#' once and each in one group. The interval is a large-sample (Wald)
#' confidence interval for the population \emph{A}, formed on the logit
#' scale by default. A value of \eqn{A = 0.5} is stochastic equality, and
#' \eqn{A > 0.5} says that the first group tends to score higher.
#' Stochastic equality (Vargha & Delaney, 2000, p. 102) is weaker than
#' equality of the two distributions: populations that differ in spread or
#' shape can have \eqn{A = 0.5}. The test reported here is of
#' \eqn{A = 0.5}. It is not a test that the distributions are identical,
#' the null hypothesis of the Wilcoxon--Mann--Whitney test (pp. 108--109).
#' Qualitative magnitude labels for \emph{A} are not reported, in keeping
#' with the DMAR convention of reporting effect sizes as numbers with
#' confidence intervals.
#'
#' \strong{Assumptions.} The two samples are independent of each other and
#' the observations within each are independent and identically
#' distributed; for paired observations use
#' \code{\link{probability_of_superiority_paired}}. The response is at
#' least ordinal. The estimate needs nothing more: no distributional
#' shape, no equality of variances, and ties are allowed. The standard
#' error, the interval, and the \emph{t} and \emph{z} tests are
#' large-sample results; \emph{The test} and \emph{When the estimated
#' variance is zero} say how they behave in small samples.
#'
#' \strong{Scale and missing values.} \emph{A} depends only on the order of
#' the observations (Vargha & Delaney, 2000, pp. 101, 107), so any
#' increasing rescoring of the response gives the same value, and an
#' ordinal response may be supplied as an ordered factor. Missing values
#' (\code{NA} and \code{NaN}) are removed group by group; the numbers
#' removed are in the \code{n_missing} attribute. Infinite values are
#' ordered as usual. Dates and date-times (classes \code{Date} and
#' \code{POSIXct}) are ordered by their numeric values, as are two time
#' differences (class \code{difftime}) in the same units. A one-column
#' matrix and a one-dimensional array are read as the vectors they are.
#' Each group needs at least two non-missing observations; with fewer the
#' function stops, since no variance can be estimated.
#'
#' \strong{What is refused, and why.} The statistic uses the order of the
#' observations and nothing else, so the function must be given objects
#' whose order is the order meant. It refuses, with a condition of class
#' \code{dmar_scores_not_ordered} (see \code{\link{dmar_metadata}}), an
#' unordered factor (its codes follow the order of \code{levels()},
#' alphabetical unless set, so the levels low, mid, high are stored as 2,
#' 3, 1, and \emph{A} computed from the codes of the example in
#' \emph{Examples} is 0.406 where the ordered levels give 0.656); a
#' character vector (strings sort alphabetically, \code{"10"} before
#' \code{"9"}); an ordered factor beside anything that is not an ordered
#' factor with the same levels in the same order (each factor numbers its
#' own levels from 1); time differences in different units, or one beside
#' plain numbers (each such object is stored in its own units); a
#' \code{Date} beside a \code{POSIXct}; and a list, data frame, or matrix
#' of several columns. Nothing is computed in any of these cases. The
#' message says which case applies and what to supply: an ordered factor
#' with its levels from lowest to highest,
#' \code{factor(x, levels = c("low", "mid", "high"), ordered = TRUE)}, or
#' numeric scores.
#'
#' \strong{Sample estimate.} With \eqn{\bar R_X} the mean rank of the
#' first sample in the pooled ranking, mid-ranks for ties,
#' \deqn{\hat A = \frac{\bar R_X - (n_1 + 1)/2}{n_2}}
#' (Vargha & Delaney, 2000, Equation 14, p. 107). Equivalently,
#' \eqn{\hat A = U / (n_1 n_2)}, with \eqn{U} the Mann--Whitney statistic
#' that counts the pairs with \eqn{X_i > Y_j} and half of the tied pairs.
#' The function computes the mean rank form, whose rounding can differ
#' from the exact ratio \eqn{U/(n_1 n_2)} in about the thirteenth decimal
#' place.
#'
#' \strong{Standard error.} Define the placements
#' \deqn{V_{10}(X_i) = \frac{1}{n_2}\sum_{j} \psi(X_i, Y_j), \qquad
#'         V_{01}(Y_j) = \frac{1}{n_1}\sum_{i} \psi(X_i, Y_j),}
#' with \eqn{\psi(x, y) = 1, \tfrac{1}{2}, 0} as \eqn{x > y, =, <}. The
#' variance estimate is
#' \deqn{\widehat{\mathrm{Var}}(\hat A) = \frac{S^2_{10}}{n_1} +
#'                                        \frac{S^2_{01}}{n_2},}
#' where \eqn{S^2_{10}} and \eqn{S^2_{01}} are the sample variances
#' (divisors \eqn{n_1 - 1} and \eqn{n_2 - 1}) of the \eqn{V_{10}} and
#' \eqn{V_{01}} placements. This is the placement (structural components)
#' estimator of DeLong, DeLong, and Clarke-Pearson (1988, p. 840) for the
#' area under a single receiver operating characteristic curve;
#' \enc{Schüürhuis}{Schuurhuis}, Konietschke, and Brunner (2025) state that the
#' variance
#' estimator of Brunner and Munzel (2000) is identical to it. It is
#' consistent for two independent samples from any pair of distributions,
#' with no parametric or equal-variance assumption. It is not unbiased in
#' general: its expectation exceeds the variance of \eqn{\hat A} by
#' \eqn{(\xi_{11} - \xi_{10} - \xi_{01})/(n_1 n_2) \ge 0}, where
#' \eqn{\xi_{11}} is the variance of \eqn{\psi(X, Y)} and \eqn{\xi_{10}}
#' and \eqn{\xi_{01}} are the covariances of two values of \eqn{\psi} that
#' share their \eqn{X} or their \eqn{Y}. The excess is zero when both
#' variables take only two values. With three continuous observations per
#' group from one distribution the variance is 7/108 and the estimator
#' averages 8/108.
#'
#' \strong{Confidence interval.} \code{ci_method = "logit"} (the default)
#' forms a Wald interval for \eqn{\mathrm{logit}(A) = \log\{A/(1-A)\}}
#' with the delta method standard error
#' \eqn{\widehat{\mathrm{SE}}(\hat A)/\{\hat A(1 - \hat A)\}},
#' \deqn{\mathrm{logit}(\hat A) \pm z_{1 - \alpha/2}\,
#'   \frac{\widehat{\mathrm{SE}}(\hat A)}{\hat A(1 - \hat A)},}
#' and transforms the two limits back with the inverse logit, so they stay
#' inside (0, 1). Pohar Perme and Manevski (2019) conclude that the DeLong
#' variance estimator is reliable and that the interval should be formed
#' on the logit scale. \code{ci_method = "wald"} returns
#' \eqn{\hat A \pm z_{1 - \alpha/2}\,\widehat{\mathrm{SE}}(\hat A)},
#' clipped to \eqn{[0, 1]}. Both intervals use the normal quantile,
#' whatever \code{test} is.
#'
#' \strong{Relation to Cliff's delta.} \eqn{A = (\delta + 1)/2}, and
#' because \eqn{\mathrm{arctanh}(2A - 1) = \mathrm{logit}(A)/2}, the logit
#' interval here and the interval of \code{\link{cliff_delta}} are the
#' same construction on the two scales. The two functions estimate the
#' variance differently, however (placement variances here; there the
#' sample version of Feng and Cliff's, 2004, Equation 2, which has a third
#' term), so their limits are not the same after the change of scale. For
#' \code{x = 1:5} and \code{y = 3:7}, \eqn{\hat A = 0.18} with logit limits
#' 0.034 and 0.576, which are \eqn{-0.931} and 0.151 on the scale of
#' \eqn{\delta}; \code{cliff_delta()} gives \eqn{\hat\delta = -0.64} with
#' limits \eqn{-0.935} and 0.177.
#'
#' \strong{The test.} The statistic is
#' \deqn{W = \frac{\hat A - 1/2}{\widehat{\mathrm{SE}}(\hat A)},}
#' reported in \code{test_statistic}. The three choices of \code{test}
#' share this statistic and differ in what it is referred to.
#' \code{"t"} gives \eqn{p = 2\,\Pr(T_f \ge |W|)} for Student's \emph{t}
#' with
#' \deqn{f = \frac{\left(S^2_{10}/n_1 + S^2_{01}/n_2\right)^2}
#'   {\dfrac{(S^2_{10}/n_1)^2}{n_1 - 1} + \dfrac{(S^2_{01}/n_2)^2}{n_2 - 1}}}
#' degrees of freedom, reported in \code{df}. The statistic, the degrees
#' of freedom, and the rejection rule are those of \enc{Schüürhuis}{Schuurhuis},
#' Konietschke, and Brunner (2025, Equations 3 and 7, the display that
#' precedes Equation 8, and Equation 8), written here in placement
#' variances; they present them as the test of Brunner and Munzel (2000),
#' whose statistic is their Equation 4.8 (p. 21) and whose degrees of
#' freedom are their Equation 5.9 (p. 22), an approximation they recommend
#' for group sizes of at least 10.
#' \code{"z"} gives \eqn{p = 2\,\Phi(-|W|)}.
#' \code{"permutation"} recomputes \eqn{W} for reassignments of the
#' \eqn{n_1 + n_2} pooled scores to groups of sizes \eqn{n_1} and
#' \eqn{n_2}: every one of the \code{choose(n_1 + n_2, n_1)} reassignments
#' when there are at most 50,000 (or when \code{exact = TRUE}), and
#' \code{R} randomly drawn ones otherwise, by the rules of
#' \code{\link{randomization_test}}. The \emph{p}-value is the share of
#' reassignments with \eqn{|W_b| \ge |W|} under enumeration, and
#' \eqn{(1 + r)/(1 + m)} with \eqn{r} such reassignments among \eqn{m}
#' random ones. A reassignment whose estimated variance is 0 has
#' \eqn{W_b = 0} when its \eqn{\hat A} is 1/2 and \eqn{W_b} infinite, with
#' the sign of \eqn{\hat A - 1/2}, otherwise. Neubert and Brunner (2007, p.
#' 5195) define only the
#' one-sided \emph{p}-value of their studentized permutation test, the
#' share of reassignments whose statistic is at least the observed one,
#' with the variance recomputed for each. \enc{Schüürhuis}{Schuurhuis} et al.
#' describe
#' its two-sided \emph{p}-value as twice the smaller tail share; the form
#' used here, the share at least as extreme in absolute value, is the one
#' \code{randomization_test()} uses, and the two can differ. The
#' permutation test is exact when the two distributions are equal, since
#' every reassignment is then equally likely, and approximate when they
#' differ in spread or shape with \eqn{A = 1/2}.
#'
#' The \emph{z} reference rejects a true \eqn{A = 1/2} too often in small
#' samples, which is why it is not the default. Rejection rates at
#' a nominal .05 with normal data and \eqn{A = 1/2}, from this function
#' (10,000 samples per row for \emph{z} and \emph{t}, Monte Carlo standard
#' error about .002; 2,000 samples for the permutation test, standard
#' error about .005, with 399 random reassignments where the
#' reassignments were not enumerated); the ratio is the standard deviation
#' of the first group over that of the second:
#' \tabular{rrrrrr}{
#'   \eqn{n_1} \tab \eqn{n_2} \tab SD ratio \tab \emph{z} \tab \emph{t} \tab
#'   permutation \cr
#'   5 \tab 5 \tab 1 \tab .086 \tab .071 \tab .047 \cr
#'   10 \tab 10 \tab 1 \tab .073 \tab .056 \tab .047 \cr
#'   8 \tab 20 \tab 1 \tab .080 \tab .062 \tab .045 \cr
#'   20 \tab 20 \tab 1 \tab .060 \tab .052 \tab .046 \cr
#'   5 \tab 5 \tab 3 \tab .084 \tab .068 \tab .048 \cr
#'   10 \tab 10 \tab 3 \tab .079 \tab .051 \tab .052 \cr
#'   8 \tab 20 \tab 3 \tab .090 \tab .062 \tab .063 \cr
#'   20 \tab 8 \tab 3 \tab .065 \tab .052 \tab .034 \cr
#'   20 \tab 20 \tab 3 \tab .062 \tab .050 \tab .052
#' }
#' Over these and the other simulations run for this function, which
#' include five-category ordinal and lognormal data and group sizes from 5
#' to 30, the rates were .056 to .099 for \emph{z}, .049 to .071 for
#' \emph{t}, and .032 to .063 for the permutation test. The \emph{t}
#' reference removes most of the excess from 10 per group upward and part
#' of it below that. These ranges describe the conditions that were run.
#' With one group of 5 or fewer and the other five or more times larger,
#' the \emph{t} reference rejected a true \eqn{A = 1/2} in .07 to .11 of
#' samples when the two distributions were equal (.073 with 5 and 25, .085
#' with 4 and 20, .112 with 3 and 30; normal data, 20,000 samples each),
#' where the permutation test is exact (the \emph{z} reference rejected in
#' .105, .124, and .172 of the same samples). When the smaller group has
#' fewer than about 6 scores, \code{test = "permutation"} is therefore the
#' test to use, unless the two groups also differ greatly in spread, the
#' case described next. When the small group also had five
#' or six times the standard deviation of the large one, so that the
#' distributions were not equal, the permutation test rejected in .08 of
#' samples with 5 and 25 and in .11 with 4 and 20 (4,000 samples each, 999
#' reassignments). When the groups are completely separated the
#' estimated variance is 0 and only the permutation test gives a
#' \emph{p}-value: \eqn{W} is infinite, and the \emph{p}-value is the share
#' of reassignments that are also completely separated (2/252 for 5 and 5
#' untied scores).
#'
#' The test and the default interval are separate procedures. The interval
#' is formed on the logit scale so that it stays inside 0 and 1, and the
#' test is on the scale of \emph{A}. They can disagree in small samples:
#' for \code{x = c(3.5, 5, 6, 7, 8)} and \code{y = c(1, 2, 3, 4, 4.2)},
#' \eqn{\hat A = .92}, the logit interval is [.486, .993], the \emph{t}
#' test gives \emph{p} = .0033, and the exact permutation test gives
#' \emph{p} = .032. A test on the logit scale would agree with the
#' interval but rejects far too rarely (.007 to .041 at a nominal .05 in
#' simulation) and is not offered.
#'
#' \strong{When the estimated variance is zero.} Two kinds of data give a
#' variance estimate of exactly 0, and they are the only two.
#' \emph{Complete separation}: every observation in one group exceeds
#' every observation in the other, so the estimate is at the end of its
#' range (\eqn{\hat A} 0 or 1). \emph{No variation}: every observation has
#' the same value, so the estimate is 0.5. In both, the two limits are
#' reported equal to the estimate under either \code{ci_method},
#' \code{se} is 0, \code{test_statistic} and \code{p_value} are \code{NA}
#' (under \code{test = "permutation"} the test is reported, as described
#' above),
#' the table's \code{interval_degenerate} attribute names the case, and a
#' warning of class \code{dmar_interval_degenerate} is given whose
#' \code{reason} element is \code{"complete_separation"} or
#' \code{"no_variation"}; the condition also carries \code{estimate},
#' \code{n} (the two group sizes), and \code{limit_feng_cliff}. The
#' reported limits are not a confidence interval with the stated coverage.
#' The zero describes the sample: the variance estimate measures how much
#' the comparisons differ from one observation to the next, and without
#' overlap they do not differ. Complete separation is common when the
#' effect is large and the samples are small. With five observations per
#' group from normal populations, it occurred in 19 percent of samples
#' when the population value of \emph{A} was 0.86 and in 59 percent when
#' it was 0.96, and across all samples the reported 95 percent limits then
#' covered the population value 79 and about 40 percent of the time, against 98
#' and 96 percent among the samples that were not separated (20,000
#' simulated samples each). Feng and Cliff (2004, p. 324, Equations 6 to
#' 8) treat this case by assuming the largest variance \eqn{\hat\delta} can
#' have, which gives the limit \eqn{(n_b - z^2)/(n_b + z^2)} when
#' \eqn{\hat\delta = 1} (and its negative when \eqn{\hat\delta = -1}), with
#' \eqn{n_b} the smaller group size; they describe the result as
#' conservative. On the scale of \emph{A} that limit is
#' \eqn{n_b/(n_b + z^2)} when \eqn{\hat A = 1} and \eqn{z^2/(n_b + z^2)}
#' when \eqn{\hat A = 0}: 0.566 and 0.434 at the 95 percent level with
#' five in the smaller group. The warning states that limit. It is not the
#' limit this function reports.
#'
#' Particular cases. Infinite values are ordered like any others, so a
#' group made up of \code{Inf} beside finite scores is completely
#' separated, and two groups made up of the same infinite value have no
#' variation. Two constant groups at different values are completely
#' separated. Groups that only touch, the largest score of one equal to
#' the smallest of the other, are not separated: the tied pair gives a
#' positive variance and an ordinary interval, which is wide
#' (\code{c(3, 4, 5)} against \code{c(1, 2, 3)} gives \eqn{\hat A = 0.944}
#' with limits 0.475 and 0.997). The mark travels with the result:
#' \code{\link{results_sentence}} writes the estimate and says that there
#' is no confidence interval, the printed table says so beneath itself,
#' \code{tidy()} and \code{glance()} carry it in the column
#' \code{interval_degenerate}, \code{\link{randomization_test}} passes on
#' the warning of \code{\link{cliff_delta}}, and
#' \code{\link{ss_aipe_cliff_delta_sensitivity}} counts a separated
#' replication as one without an interval. The randomization test remains
#' valid in both cases.
#'
#' \strong{Relation to other measures.} \emph{A} is the area under the
#' receiver operating characteristic curve (AUC) when the scores are used
#' to tell the two groups apart, and \eqn{\hat A = U/(n_1 n_2)} for the
#' Mann--Whitney \emph{U}. Cliff's \eqn{\delta} is \eqn{2A - 1}. The
#' common language effect size of McGraw and Wong (1992), as
#' \code{\link{cles}} computes it, is \eqn{\Phi(\delta/\sqrt{2})} with
#' \eqn{\delta} the standardized mean difference, which is
#' \eqn{\Pr(X > Y)} for normal distributions with a common variance;
#' \emph{A} estimates that probability (with ties split) without those
#' assumptions.
#'
#' \strong{Reading the output.} In the second example below the first
#' level of \code{treatment}, Control, is group 1, with 246 children
#' against 64. \eqn{\hat A = 0.429}: a randomly drawn control child has
#' the higher \code{iq_8} than a randomly drawn child from the bloomer
#' group with estimated probability .43, ties counting one half. The 95
#' percent logit interval is [0.351, 0.511], and the \emph{t} test of
#' \eqn{A = 1/2} has \eqn{W = -1.72} on 92.5 degrees of freedom,
#' \emph{p} = .089.
#'
#' @references
#' Brunner, E., & Munzel, U. (2000). The nonparametric Behrens-Fisher problem:
#'   Asymptotic theory and a small-sample approximation. \emph{Biometrical
#'   Journal, 42}(1), 17--25.
#'   \doi{10.1002/(SICI)1521-4036(200001)42:1<17::AID-BIMJ17>3.0.CO;2-U}
#'
#' DeLong, E. R., DeLong, D. M., & Clarke-Pearson, D. L. (1988). Comparing the
#'   areas under two or more correlated receiver operating characteristic
#'   curves: A nonparametric approach. \emph{Biometrics, 44}(3), 837--845.
#'   \doi{10.2307/2531595}
#'
#' Feng, D., & Cliff, N. (2004). Monte Carlo evaluation of ordinal d with
#'   improved confidence interval. \emph{Journal of Modern Applied
#'   Statistical Methods, 3}(2), 322--332. \doi{10.22237/jmasm/1099267560}
#'
#' McGraw, K. O., & Wong, S. P. (1992). A common language effect size
#'   statistic. \emph{Psychological Bulletin, 111}(2), 361--365.
#'   \doi{10.1037/0033-2909.111.2.361}
#'
#' Neubert, K., & Brunner, E. (2007). A studentized permutation test for
#'   the non-parametric Behrens-Fisher problem. \emph{Computational
#'   Statistics & Data Analysis, 51}(10), 5192--5204.
#'   \doi{10.1016/j.csda.2006.05.024}
#'
#' Pohar Perme, M., & Manevski, D. (2019). Confidence intervals for the
#'   Mann-Whitney test. \emph{Statistical Methods in Medical Research,
#'   28}(12), 3755--3768. \doi{10.1177/0962280218814556}
#'
#' \enc{Schüürhuis}{Schuurhuis}, S., Konietschke, F., & Brunner, E. (2025). A
#' new approach
#'   to the nonparametric Behrens-Fisher problem with compatible
#'   confidence intervals. \emph{arXiv}, 2504.01796.
#'   \url{https://arxiv.org/abs/2504.01796}
#'
#' Vargha, A., & Delaney, H. D. (2000). A critique and improvement of the CL
#'   common language effect size statistics of McGraw and Wong.
#'   \emph{Journal of Educational and Behavioral Statistics, 25}(2),
#'   101--132. \doi{10.3102/10769986025002101}
#'
#' @examples
#' # Two numeric vectors.
#' set.seed(113)
#' x <- rnorm(40, mean = 0.6)
#' y <- rnorm(40, mean = 0)
#' vargha_delaney_A(x, y)
#'
#' # Ten events and sixteen nonevents scored in three ordered categories.
#' # An event with a higher score wins, and an equal score contributes 1/2.
#' event <- rep(0:2, c(1, 2, 7))
#' nonevent <- rep(0:2, c(8, 5, 3))
#' roc <- vargha_delaney_A(event, nonevent, roc = TRUE)
#' attr(roc, "roc_counts")
#' # For the distinct equal-variance normal model, compare cles(smd = 0.6).
#'
#' # Formula interface on the pygmalion field experiment. The first factor
#' # level (Control) forms group 1, so A below 0.5 says a randomly drawn
#' # control child tends to score below a child from the bloomer group.
#' vargha_delaney_A(iq_8 ~ treatment, data = pygmalion)
#'
#' # Wald (untransformed) interval rather than logit.
#' vargha_delaney_A(x, y, ci_method = "wald")
#'
#' # The studentized permutation test and the normal reference. With
#' # 40 per group the reassignments are sampled, so a seed is given.
#' # R = 2000 keeps the example quick; a reported p-value
#' # deserves the default of 10,000.
#' vargha_delaney_A(x, y,
#'   test = "permutation", R = 2000,
#'   seed = 113
#' )
#' vargha_delaney_A(x, y, test = "z")
#'
#' # An ordinal response is supplied as an ordered factor with its levels
#' # stated from lowest to highest. The unordered factors rating_1 and
#' # rating_2 themselves are refused, with a message that says why: their
#' # codes follow the alphabetical order of the labels (high, low, mid).
#' rating_1 <- factor(c("low", "mid", "high", "high"))
#' rating_2 <- factor(c("low", "low", "mid", "high"))
#' lev <- c("low", "mid", "high")
#' vargha_delaney_A(
#'   factor(rating_1, levels = lev, ordered = TRUE),
#'   factor(rating_2, levels = lev, ordered = TRUE)
#' )
#'
#' # Completely separated groups: the estimated variance is 0, the two
#' # limits equal the estimate, and a warning says that they are not a
#' # confidence interval. The permutation test still gives a p-value, the
#' # share of the 252 reassignments that are also completely separated.
#' separated <- vargha_delaney_A(6:10, 1:5, test = "permutation")
#' separated
#' results_sentence(separated)
#'
#' @author Ken Kelley \email{kkelley@@nd.edu}
#'
#' @seealso \code{\link{auc_pooled}} for whole-cluster resampling,
#'   \code{\link{cliff_delta}},
#'   \code{\link{probability_of_superiority_paired}},
#'   \code{\link{randomization_test}}, \code{\link{cles}},
#'   \code{\link{smd}}, \code{\link{ci_smd}}, \code{\link{cohen_kappa}}
#'
#' @concept probability of superiority
#' @concept Vargha-Delaney A
#'
#' @keywords htest nonparametric
#'
#' @family effect size estimates
#'
#' @export
vargha_delaney_A <- function(x, y = NULL, data = NULL,
                             conf_level = 0.95,
                             ci_method = c("logit", "wald"),
                             test = c("t", "permutation", "z"),
                             exact = NULL,
                             R = 10000L,
                             seed = NULL, roc = FALSE) {
  .dmar_check_flag(roc, "roc")
  .dmar_check_seed(seed)

  if (!missing(test)) {
    .dmar_check_method(test, "test")
  }
  if (!missing(ci_method)) {
    .dmar_check_method(ci_method, "ci_method")
  }
  ci_method <- match.arg(ci_method)
  test <- match.arg(test)
  .dominance_check_conf_level(conf_level)
  draws_supplied <- !missing(R)
  if (draws_supplied && test != "permutation") {
    .dmar_refuse_argument(
      c(
        "The 'R' argument counts random rearrangements. Omit it, ",
        'or use test = "permutation" and exact = FALSE.'
      ),
      arg = "R"
    )
  }
  if (test == "permutation") {
    if (!is.null(exact) &&
          !(is.logical(exact) && is.null(dim(exact)) &&
              length(exact) == 1L && !is.na(exact))) {
      .dmar_refuse_argument(
        "'exact' must be NULL, TRUE, or FALSE.",
        arg = "exact"
      )
    }
    R <- .dmar_check_count(R, "R")
  }

  if (inherits(x, "formula")) {
    if (is.null(data)) {
      .dmar_refuse_argument(
        "'data' must be supplied when 'x' is a formula.",
        arg = c("data", "x")
      )
    }
    # Missing values are kept in the model frame, so that the outcome is
    # seen as the user gave it (a matrix outcome, cbind(s, t) ~ g, is
    # refused before a row index can be recycled over its columns) and the
    # missing outcomes of each group are counted.
    mf <- stats::model.frame(x, data = data, na.action = stats::na.pass)
    if (ncol(mf) != 2L || NROW(mf[[2L]]) != nrow(mf) ||
          NCOL(mf[[2L]]) != 1L) {
      .dmar_refuse_argument(
        "Formula must have one outcome and one grouping variable.",
        arg = NULL
      )
    }
    outcome <- names(mf)[1L]
    y_vals <- .dominance_vector(mf[[1L]], outcome)
    g_vals <- as.factor(mf[[2L]])
    # The two groups are the levels observed with an outcome, as they were
    # when incomplete rows left the model frame; a level with no such row
    # is not a group.
    lvl <- levels(droplevels(g_vals[!is.na(g_vals) & !is.na(y_vals)]))
    if (length(lvl) != 2L) {
      .dmar_refuse_argument(
        "Grouping variable must have exactly two observed levels.",
        arg = NULL
      )
    }
    scores <- .dominance_scores(
      y_vals[which(g_vals == lvl[1L])],
      y_vals[which(g_vals == lvl[2L])],
      outcome, outcome, "vargha_delaney_A"
    )
  } else {
    if (is.null(y)) {
      .dmar_refuse_argument(
        "Supply 'y' (or a formula in 'x' with 'data').",
        arg = c("y", "x", "data")
      )
    }
    scores <- .dominance_scores(x, y, "x", "y", "vargha_delaney_A")
  }
  x_vec <- scores[["x"]]
  y_vec <- scores[["y"]]

  n_1 <- length(x_vec)
  n_2 <- length(y_vec)
  if (n_1 < 2L || n_2 < 2L) {
    .dmar_refuse_argument(
      "Each sample must have at least 2 non-missing observations.",
      arg = NULL
    )
  }

  if (test == "permutation") {
    n_possible <- choose(as.double(n_1) + n_2, n_1)
    use_exact <- .rt_exact_reassignments(exact, n_possible, draws_supplied)
  }

  # --- Point estimate via mean ranks (handles ties via mid-ranks).
  combined <- c(x_vec, y_vec)
  ranks_combined <- rank(combined, ties.method = "average")
  R_bar_x <- mean(ranks_combined[seq_len(n_1)])
  A <- (R_bar_x - (n_1 + 1)/2)/n_2

  # --- DeLong-DeLong-Clarke-Pearson (1988) variance via placement components.
  # The placements come from ranks (.dominance_placements()), not from the
  # n_1 by n_2 matrix of pairwise comparisons.
  placements <- .dominance_placements(x_vec, y_vec)
  V_10 <- placements[["V_10"]] # length n_1: P(X_i > Y) + 0.5 P(X_i = Y) | X_i
  V_01 <- placements[["V_01"]] # length n_2: P(X > Y_j) + 0.5 P(X = Y_j) | Y_j
  S2_10 <- stats::var(V_10)
  S2_01 <- stats::var(V_01)
  var_A <- S2_10/n_1 + S2_01/n_2
  se_A <- sqrt(max(0, var_A))

  # The estimated variance is 0 exactly when the groups are completely
  # separated or every observation has the same value. The limits below
  # are then both equal to A, and the warning says what they are not.
  degenerate <- NULL
  if (A == 0 || A == 1) {
    degenerate <- .dominance_degenerate_interval(
      "vargha_delaney_A", "complete_separation",
      paste0("the groups are completely separated (A = ", A, ")"),
      estimate = A, n = c(n_1, n_2), conf_level = conf_level,
      test_reported = test == "permutation"
    )
  } else if (min(combined) == max(combined)) {
    degenerate <- .dominance_degenerate_interval(
      "vargha_delaney_A", "no_variation",
      "all observations have the same value",
      estimate = A, n = c(n_1, n_2), conf_level = conf_level,
      test_reported = test == "permutation"
    )
  }

  z_crit <- stats::qnorm((1 - conf_level)/2, lower.tail = FALSE)

  if (ci_method == "logit" && A > 0 && A < 1 && se_A > 0) {
    logit_A <- log(A/(1 - A))
    se_logit_A <- se_A/(A*(1 - A))
    lo_logit <- logit_A - z_crit*se_logit_A
    hi_logit <- logit_A + z_crit*se_logit_A
    ci_lower <- 1/(1 + exp(-lo_logit))
    ci_upper <- 1/(1 + exp(-hi_logit))
  } else {
    ci_lower <- max(0, A - z_crit*se_A)
    ci_upper <- min(1, A + z_crit*se_A)
  }

  # --- The test of A = 1/2. One statistic, W = (A - 1/2) / se, and three
  # reference distributions: Student's t with the Satterthwaite degrees
  # of freedom of the two placement variances (Schüürhuis, Konietschke, &
  # Brunner, 2025, Equations 7 and 8, written here in placement
  # variances), the distribution of W over reassignments of the scores to
  # the two groups, and the standard normal distribution. With an estimated
  # variance of 0 the t and z tests are not defined;
  # the permutation test is, with W infinite (complete separation) or 0
  # (every score equal).
  test_statistic <- if (se_A > 0) (A - 0.5)/se_A else NA_real_
  p_value <- NA_real_
  df_t <- NA_real_
  resampling <- NULL
  if (test == "permutation") {
    .dmar_local_seed(seed)
    perm <- .dominance_permutation_test(
      x_vec, y_vec, use_exact, R, n_possible
    )
    if (!(se_A > 0)) test_statistic <- perm[["W"]]
    p_value <- perm[["p_value"]]
    resampling <- perm[c("exact", "n_arrangements", "n_resamples_used")]
  } else if (se_A > 0) {
    if (test == "t") {
      v_1 <- S2_10/n_1
      v_2 <- S2_01/n_2
      df_t <- ((v_1 + v_2)^2)/((v_1^2)/(n_1 - 1) + (v_2^2)/(n_2 - 1))
      p_value <- 2*stats::pt(-abs(test_statistic), df_t)
    } else {
      p_value <- 2*stats::pnorm(-abs(test_statistic))
    }
  }

  out <- data.frame(
    A = A,
    se = se_A,
    ci_lower = ci_lower,
    ci_upper = ci_upper,
    test_statistic = test_statistic,
    p_value = p_value,
    n_1 = n_1,
    n_2 = n_2,
    ci_method = ci_method,
    df = df_t,
    test = test,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  # A DMAR result table that records its confidence level, so that the console
  # prints it and results_sentence() reports it.
  out <- .as_dmar_tbl(out,
    conf_level = conf_level,
    subclass = "dmar_vargha_delaney_A"
  )
  if (roc) {
    pairs <- as.double(n_1) * n_2
    counts <- c(n_event = n_1, n_nonevent = n_2,
                concordant_pairs = round(pairs * placements[["p_greater"]]),
                discordant_pairs = round(pairs * placements[["p_less"]]),
                tied_pairs = round(pairs * placements[["p_tied"]]))
    attr(out, "roc_counts") <- counts
    .auc_sparse_warning(n_1, counts[["discordant_pairs"]])
  }
  attr(out, "n_missing") <- scores[["n_missing"]]
  # Present only when the estimated variance is 0, and only under the
  # permutation test, respectively.
  attr(out, "interval_degenerate") <- degenerate
  attr(out, "resampling") <- resampling
  .dmar_seal_result(out)
}

# The lines a table of vargha_delaney_A() adds beneath itself: that its
# limits are not a confidence interval when the estimated variance is 0,
# and how many reassignments its permutation test compared.
#' @exportS3Method .dmar_tbl_footer dmar_vargha_delaney_A
#' @noRd
.dmar_tbl_footer.dmar_vargha_delaney_A <- function(x, ...) {
  lines <- .dmar_footer_add(
    NextMethod(), .dominance_degenerate_footer(x),
    "interval_degenerate"
  )
  rs <- attr(x, "resampling", exact = TRUE)
  if (is.list(rs) && !is.null(rs[["n_resamples_used"]])) {
    lines <- .dmar_footer_add(lines, if (isTRUE(rs[["exact"]])) {
      sprintf(
        "Permutation test: all %s reassignments",
        format(rs[["n_resamples_used"]], scientific = FALSE)
      )
    } else {
      sprintf(
        "Permutation test: %s random reassignments",
        format(rs[["n_resamples_used"]], scientific = FALSE)
      )
    }, "resampling")
  }
  lines
}

# The broom verbs for vargha_delaney_A(). The generic wide tidier would
# name the row after its one label column, ci_method ("logit"), so the
# row is named for the estimate, A, with the test and the interval in the
# package's column convention and the confidence level beside them. The
# logical interval_degenerate says in the row itself that the limits are
# not a confidence interval (an estimated variance of 0), so that the
# mark stays with the row in a stack.
#' @rdname dmar_tidiers
#' @importFrom generics tidy
#' @exportS3Method generics::tidy
tidy.dmar_vargha_delaney_A <- function(x, ...) {
  .dmar_unused_dots(...)
  x <- .dmar_verified_result(x)
  data.frame(
    term = rep("A", nrow(x)),
    estimate = x[["A"]],
    se = x[["se"]],
    statistic = x[["test_statistic"]],
    p_value = x[["p_value"]],
    df = x[["df"]] %||% rep(NA_real_, nrow(x)),
    test = x[["test"]] %||% rep(NA_character_, nrow(x)),
    ci_lower = x[["ci_lower"]],
    ci_upper = x[["ci_upper"]],
    conf_level = rep(attr(x, "conf_level") %||% NA_real_, nrow(x)),
    n_1 = x[["n_1"]],
    n_2 = x[["n_2"]],
    interval_degenerate = rep(
      !is.null(attr(x, "interval_degenerate", exact = TRUE)), nrow(x)
    ),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

#' @rdname dmar_tidiers
#' @importFrom generics glance
#' @exportS3Method generics::glance
glance.dmar_vargha_delaney_A <- function(x, ...) {
  x <- .dmar_verified_result(x)
  tidy.dmar_vargha_delaney_A(x, ...)
}
