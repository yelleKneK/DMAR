#' Community Reinforcement Approach Drinking Trial With Homeless
#' Alcohol-Dependent Individuals (Smith, Meyers, & Delaney, 1998)
#'
#' Nine-month follow-up drinking outcomes for the \emph{N} = 88
#' homeless alcohol-dependent participants in Smith, Meyers, and
#' Delaney's (1998) randomized clinical trial of the Community
#' Reinforcement Approach (CRA), published in the \emph{Journal
#' of Consulting and Clinical Psychology}. Participants were
#' recruited from the Salvation Army Adult Rehabilitation Center
#' in Albuquerque, New Mexico across two consecutive cohorts and
#' were randomized to CRA, to CRA augmented with disulfiram, or
#' to standard care. The outcome is the participant's average
#' number of standard drinks per week at the nine-month follow-up,
#' reported in both raw form (markedly right-skewed) and after a
#' base-ten log transformation that approximately normalizes the
#' distribution used in the original published analyses. The data
#' are reproduced in Maxwell, Delaney, and Kelley (2027,
#' \emph{Designing Experiments and Analyzing Data: A Model
#' Comparison Perspective}, 4th ed., Routledge), Chapter 3,
#' Section 3.10.4, as the textbook's worked example of a
#' between-subjects analysis of variance with a heavily skewed
#' outcome.
#'
#' @format A data frame with 88 observations on 5 variables.
#' \describe{
#'   \item{\code{id}}{Sequential participant identifier, 1 to 88.}
#'   \item{\code{cohort}}{Factor with levels \code{1} and \code{2}.
#'     The study enrolled two consecutive cohorts. Cohort 1
#'     compared three conditions (Standard, CRA, and
#'     CRA + Disulfiram); Cohort 2 dropped the disulfiram cell on
#'     the basis of Cohort 1 results and compared Standard against
#'     CRA only.}
#'   \item{\code{treatment}}{Factor with levels \code{Standard},
#'     \code{CRA}, and \code{CRA + Disulfiram}, the randomly
#'     assigned treatment condition.}
#'   \item{\code{drinks_per_week}}{Average number of standard
#'     drinks per week at the nine-month follow-up. Bounded below
#'     at zero and markedly right-skewed (range 0 to 624.6, mean
#'     36.9, median 3.8).}
#'   \item{\code{log_drinks}}{Common-log transformation
#'     \eqn{\log_{10}(x + 1)} of \eqn{x = } \code{drinks_per_week},
#'     the scale on
#'     which Smith, Meyers, and Delaney (1998) ran their primary
#'     between-groups analyses to obtain approximate normality.
#'     The plus-one inside the logarithm keeps the zero values
#'     finite (and mapped to zero).}
#' }
#'
#' @details
#' \strong{Per-cell sample sizes.} The (\code{cohort},
#' \code{treatment}) crosstab is incomplete by design:
#' \tabular{lrrr}{
#'                  \tab Standard \tab CRA \tab CRA + Disulfiram \cr
#'   Cohort 1       \tab 17       \tab 15  \tab 19               \cr
#'   Cohort 2       \tab 20       \tab 17  \tab (not run)        \cr
#' }
#' Treatment marginals sum to 37 Standard, 32 CRA, and 19
#' CRA + Disulfiram; cohort marginals sum to 51 in Cohort 1 and
#' 37 in Cohort 2.
#'
#' \strong{The authors, the published article, and the textbook.}
#' The trial was conducted and reported by Jane Ellen Smith,
#' Robert J. Meyers, and Harold D. Delaney, all then in the
#' Department of Psychology at the University of New Mexico.
#' Smith and Meyers were the substantive PIs of an extensive
#' program of CRA research; Meyers (with N. H. Azrin) is widely
#' associated with the dissemination of CRA and is the developer
#' of the related Community Reinforcement and Family Training
#' (CRAFT) intervention. Delaney is a quantitative psychologist
#' who served as the trial's methodologist. In DMAR the data are
#' included as a worked-example benchmark because they appear in
#' Maxwell, Delaney, and Kelley (2027), Chapter 3, Section 3.10.4,
#' as the running example for the consequences of skipping a
#' normalizing transformation when fitting an analysis of variance
#' to a markedly skewed outcome.
#'
#' The original published article is
#'
#' \itemize{
#'   \item Smith, J. E., Meyers, R. J., and Delaney, H. D.
#'     (1998). The community reinforcement approach with
#'     homeless alcohol-dependent individuals.
#'     \emph{Journal of Consulting and Clinical Psychology, 66}(3),
#'     541--548. \doi{10.1037/0022-006X.66.3.541}
#' }
#'
#' and the textbook reproduction (with Section 3.10.4 of Maxwell, Delaney, and
#' Kelley, 2027
#' devoted to the worked analysis) is
#'
#' \itemize{
#'   \item Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027).
#'     \emph{Designing experiments and analyzing data: A model
#'     comparison perspective} (4th ed.). Routledge.
#' }
#'
#' \strong{The Community Reinforcement Approach (CRA).} CRA is a
#' behavioral treatment for alcohol-use disorder developed by
#' Nathan Azrin and colleagues in the 1970s. It uses operant
#' conditioning principles to align vocational, marital, social,
#' and recreational reinforcers in the patient's natural
#' environment with abstinence rather than drinking. CRA had
#' previously been evaluated in housed populations; Smith, Meyers,
#' and Delaney (1998) extended its evidence base to homeless
#' alcohol-dependent individuals, the population represented in
#' these data.
#'
#' \strong{Disulfiram (Antabuse).} The CRA + Disulfiram condition
#' added disulfiram, a long-standing pharmacological adjunct that
#' produces an aversive reaction on alcohol consumption. The
#' Cohort 1 finding that adding disulfiram offered little
#' incremental benefit over CRA alone motivated dropping the
#' disulfiram cell in Cohort 2.
#'
#' \strong{Design and analysis.} The published analyses fit a
#' one-way analysis of variance to \code{log_drinks} (the raw
#' \code{drinks_per_week} variable violates the normality
#' assumption badly enough that the omnibus inference is
#' misleading without transformation; see Maxwell, Delaney, and
#' Kelley, 2027, Section 3.10.4). Useful contrasts include CRA
#' versus Standard within each cohort, CRA versus
#' CRA + Disulfiram within Cohort 1 to estimate the incremental
#' benefit of disulfiram, and pooling across cohorts to estimate
#' an overall CRA-versus-Standard effect.
#'
#' \strong{Use as a DMAR benchmark.} This data set is the
#' canonical DMAR example for one-way between-subjects analysis
#' with a heavily right-skewed continuous outcome. Methods that
#' pair naturally with the data set include the one-way analysis
#' of variance, planned contrasts (\code{\link{contrast_test}}),
#' the standardized mean difference (\code{\link{smd}},
#' \code{\link{ci_smd}}), Cliff's delta
#' (\code{\link{cliff_delta}}), the probability of superiority,
#' and accuracy in parameter estimation sample size planning
#' (\code{\link{ss_aipe_smd}}, \code{\link{ss_power_smd}}). The
#' contrast between an ANOVA fit to \code{drinks_per_week} and
#' one fit to \code{log_drinks} is a clean teaching example for
#' the consequences of skipping a normalizing transformation.
#'
#' \strong{What is and is not here.} The published paper reports
#' drinking outcomes at multiple follow-up timepoints (2, 6, 9,
#' and 12 months) along with several demographic and clinical
#' covariates. The values distributed here cover the nine-month
#' follow-up only and contain no demographic or covariate
#' information. Anyone wanting the full longitudinal trajectories
#' or the covariate set should consult Smith, Meyers, and Delaney
#' (1998) directly.
#'
#' @author Ken Kelley
#'
#' @source
#' Smith, J. E., Meyers, R. J., and Delaney, H. D. (1998). The
#' community reinforcement approach with homeless alcohol-dependent
#' individuals. \emph{Journal of Consulting and Clinical
#' Psychology, 66}(3), 541--548.
#' \doi{10.1037/0022-006X.66.3.541}
#'
#' Also reproduced in Maxwell, Delaney, and Kelley (2027), Chapter 3.
#'
#' The data are distributed openly with the companion materials of
#' Maxwell, Delaney, and Kelley (2027), \emph{Designing Experiments
#' and Analyzing Data: A Model Comparison Perspective}, and are
#' redistributed here on that basis.
#'
#' @references
#' Smith, J. E., Meyers, R. J., and Delaney, H. D. (1998). The
#' community reinforcement approach with homeless alcohol-dependent
#' individuals. \emph{Journal of Consulting and Clinical
#' Psychology, 66}(3), 541--548.
#' \doi{10.1037/0022-006X.66.3.541}
#'
#' Maxwell, S. E., Delaney, H. D., & Kelley, K. (2027).
#' \emph{Designing experiments and analyzing data: A model
#' comparison perspective} (4th ed.). Routledge.
#' (See Chapter 3 on between-subjects analysis of variance and
#' Section 3.10 on transformations.)
#'
#' Kelley, K. (2026). \emph{DMAR: Methods for the design,
#' measurement, and analysis of human-centered outcomes in R}
#' [R package]. \url{https://github.com/yelleKneK/DMAR}
#'
#' @examples
#' data(drinks_trial)
#' str(drinks_trial)
#'
#' # Per-cell sample sizes by cohort and treatment.
#' with(drinks_trial, table(cohort, treatment))
#'
#' # Right skew of the raw outcome versus the log-transformed scale
#' # used in the published analyses.
#' summary(drinks_trial$drinks_per_week)
#' summary(drinks_trial$log_drinks)
#'
#' # One-way analysis of variance on the log scale, treating the
#' # five filled (cohort, treatment) cells as the design.
#' fit <- aov(log_drinks ~ cohort:treatment, data = drinks_trial)
#' summary(fit)
#'
#' # Standardized mean difference (Cohen's d) for every pairwise
#' # (two-way) comparison of the three treatments, on the normalizing
#' # log scale. The loop assembles a table of d with its 95%
#' # confidence interval for each of the three possible pairs.
#' groups <- split(drinks_trial$log_drinks, drinks_trial$treatment)
#' cmp <- combn(names(groups), 2)
#' smd_table <- do.call(rbind, lapply(seq_len(ncol(cmp)), function(j) {
#'   g1 <- groups[[cmp[1, j]]]
#'   g2 <- groups[[cmp[2, j]]]
#'   d <- smd(group_1 = g1, group_2 = g2)[["value"]]
#'   ci <- ci_smd(smd = d, n_1 = length(g1), n_2 = length(g2))
#'   data.frame(
#'     comparison = paste(cmp[1, j], "vs", cmp[2, j]),
#'     d          = round(d, 3),
#'     ci_lower   = round(ci[["value"]][ci[["term"]] == "ci_lower"], 3),
#'     ci_upper   = round(ci[["value"]][ci[["term"]] == "ci_upper"], 3)
#'   )
#' }))
#' smd_table
#' @keywords datasets
"drinks_trial"
