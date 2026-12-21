#' Within-Cluster ROC Areas for One or Two Scoring Rules
#'
#' Estimate the area under the ROC curve (AUC) separately in each cluster.
#' Comparing an event and a non-event within the same cluster gives one point
#' for correct ordering and half a point for a tie. Each cluster can then be
#' given equal weight in an average, often called the macro AUC.
#'
#' @param score Numeric scores, one per observation.
#' @param event Logical outcomes. \code{TRUE} identifies an event.
#' @param cluster Cluster IDs, one per observation.
#' @param min_per_class Minimum complete observations in each outcome class
#'   for an included cluster. The default is two. Setting this to one admits
#'   clusters with a single event or non-event for a descriptive AUC.
#' @param higher Logical. If \code{TRUE}, a larger score indicates an event.
#'   The direction applies to both scores. Reverse the sign of one score
#'   before the call if the two scoring rules have opposite directions.
#' @param score_2 Optional second score measured on the same observations.
#'   Both AUCs and their first-minus-second difference use the same cases.
#'
#' @return A \code{dmar_tbl} with one row per observed, nonmissing cluster ID
#'   in order of first appearance. Columns give the cluster ID, complete
#'   event and non-event counts, the number of rows with missing outcomes or
#'   scores, inclusion status, the exclusion reason and the AUC. When a second
#'   score is supplied, \code{auc_2} and \code{difference} are also returned.
#'   Areas and differences are missing for ineligible clusters. Attributes
#'   give the number of records with missing cluster IDs
#'   (\code{n_missing_cluster}), counts of excluded clusters by reason
#'   (\code{exclusions}), the threshold (\code{min_per_class}) and score
#'   direction (\code{higher}).
#'
#' @details The equal-weight mean estimates average within-cluster ranking
#'   accuracy among clusters meeting the specified inclusion rule under the
#'   observation and missing-data process. Changing the rule can change the
#'   target population. A pooled AUC also compares scores from different
#'   clusters and gives greater weight to larger classes. For example, a shift
#'   in one site's score scale can change the pooled AUC while leaving each
#'   site's within-site ordering intact.
#'
#'   For independently sampled, identically distributed clusters, the usual
#'   one-sample t interval on the eligible AUCs gives a large-sample interval
#'   for their population mean. Use the within-cluster differences for the
#'   paired comparison. The degrees of freedom are the number of included
#'   clusters minus one. Few clusters, highly skewed scores across clusters,
#'   or zero empirical variation can make normal-theory inference unreliable.
#'   A single cluster supports a descriptive estimate. For planning, the
#'   sampling unit in \code{\link{ss_aipe_mean}} is an eligible cluster.
#' @references Hanley, J. A., & McNeil, B. J. (1982). The meaning and use of
#'   the area under a receiver operating characteristic (ROC) curve.
#'   \emph{Radiology, 143}, 29--36. \doi{10.1148/radiology.143.1.7063747}
#' @seealso \code{\link{auc_pooled}}, \code{\link{auc_difference}},
#'   \code{\link{vargha_delaney_A}}
#' @examples
#' set.seed(42)
#' site <- rep(seq_len(30), each = 8)
#' event <- rep(rep(c(FALSE, TRUE), each = 4), 30)
#' score <- rnorm(length(event), mean = event)
#' score_2 <- score + rnorm(length(event), sd = 0.5)
#' by_site <- auc_by_cluster(score, event, site, score_2 = score_2)
#' areas <- by_site$auc[by_site$included]
#' changes <- by_site$difference[by_site$included]
#' mean(areas)
#' stats::t.test(areas)$conf.int
#' stats::t.test(changes)$conf.int
#' @export
auc_by_cluster <- function(score, event, cluster, min_per_class = 2L,
                           higher = TRUE, score_2 = NULL) {
  .dmar_check_flag(higher, "higher")
  min_per_class <- .dmar_check_count(min_per_class, "min_per_class")
  if (!is.logical(event) || !is.null(dim(event))) {
    .dmar_refuse_argument("Supply a logical vector of event indicators.",
      arg = "event"
    )
  }
  check_score <- function(x, arg) {
    numeric_vector <- is.numeric(x) && !is.complex(x) && is.null(dim(x))
    if (!numeric_vector || length(x) != length(event) || any(is.infinite(x))) {
      .dmar_refuse_argument(
        paste0("Supply one finite or missing numeric '", arg, "' per outcome."),
        arg = arg
      )
    }
  }
  check_score(score, "score")
  paired <- !is.null(score_2)
  if (paired) check_score(score_2, "score_2")
  vector_ids <- is.atomic(cluster) && is.null(dim(cluster))
  if (!vector_ids || length(cluster) != length(event)) {
    .dmar_refuse_argument("Supply one cluster ID per observation.",
      arg = "cluster"
    )
  }
  ids <- unique(cluster[!is.na(cluster)])
  if (!length(ids)) {
    .dmar_refuse_argument("At least one nonmissing cluster ID is required.",
      arg = "cluster"
    )
  }
  id <- match(cluster, ids)
  complete <- !is.na(id) & !is.na(event) & !is.na(score)
  if (paired) complete <- complete & !is.na(score_2)
  n <- length(ids)
  n_event <- tabulate(id[complete & event], nbins = n)
  n_nonevent <- tabulate(id[complete & !event], nbins = n)
  n_missing <- tabulate(id, nbins = n) - n_event - n_nonevent
  reason <- rep(NA_character_, n)
  reason[n_event < min_per_class | n_nonevent < min_per_class] <-
    "below_min_per_class"
  reason[n_event == 0L] <- "no_events"
  reason[n_nonevent == 0L] <- "no_nonevents"
  reason[n_event == 0L & n_nonevent == 0L] <- "no_complete_cases"
  included <- is.na(reason)
  rows <- which(complete & included[id])
  groups <- split(rows, factor(id[rows], levels = seq_len(n)))
  area <- function(i, scores) {
    index <- groups[[i]]
    e <- event[index]
    placements <- .dominance_placements(scores[index[e]], scores[index[!e]])
    correct <- if (higher) placements$p_greater else placements$p_less
    correct + 0.5*placements$p_tied
  }
  areas <- function(scores) {
    out <- rep(NA_real_, n)
    out[included] <- vapply(which(included), area, numeric(1), scores = scores)
    out
  }
  out <- data.frame(
    cluster = ids, n_event = n_event, n_nonevent = n_nonevent,
    n_missing = n_missing, included = included, reason = reason,
    auc = areas(score), row.names = NULL
  )
  if (paired) {
    out$auc_2 <- areas(score_2)
    out$difference <- out$auc - out$auc_2
  }
  attr(out, "n_missing_cluster") <- sum(is.na(id))
  attr(out, "exclusions") <- table(reason)
  attr(out, "min_per_class") <- min_per_class
  attr(out, "higher") <- higher
  .as_dmar_tbl(out)
}
