#' Pooled AUC With Independent Cases or Clusters
#'
#' Estimate the probability that an event has a higher score than a non-event,
#' giving half credit to a tie. Scores from all included cases are pooled.
#' @param score Numeric scores, with direction specified by \code{higher}.
#' @param event Logical event status. \code{TRUE} indicates the positive class.
#' @param cluster Optional independent cluster IDs. Supplied clusters are
#'   sampled as whole units. Cases within a cluster can be dependent.
#' @param higher Logical. Are larger scores more indicative of the event?
#' @param B Number of attempted bootstrap samples.
#' @param conf_level Nominal level of the pointwise percentile interval.
#' @param progress Optional callback with attempted and total resamples.
#' @param seed Optional seed preserving the caller's random stream.
#' @details The target compares two draws from the size-weighted, pooled event
#'   and non-event score distributions. Every observed positive-negative pair
#'   contributes, including pairs in the same cluster. This differs from
#'   averaging a separate AUC for each cluster. The bootstrap samples observed
#'   clusters with replacement, preserving every case of each sampled cluster.
#'   Without cluster IDs it resamples independent cases within outcome class,
#'   conditioning on the observed class sizes. A cluster sample lacking one
#'   class has no AUC and is counted as a failure.
#'
#' Small event counts can give poor interval coverage. In a ranking calibration
#'   with population AUC .95 and fewer than ten relevant passages, the median
#'   coverage of a nominal .95 placement-based interval was .82. Those values
#'   describe the evaluated designs. Bootstrap intervals can also be unstable
#'   with few independent clusters or scarce score reversals.
#' @return One row with the AUC, interval, event and non-event counts,
#'   counts of concordant, tied and discordant pairs, and the number of
#'   independent sampling units. Missing records and resampling counts are
#'   available as attributes.
#' @seealso \code{\link{auc_by_cluster}}, \code{\link{auc_difference}}
#' @examples
#' set.seed(5)
#' scores <- rnorm(80)
#' auc_pooled(scores, rep(c(TRUE, FALSE), 40), B = 400, seed = 31)
#' @export
auc_pooled <- function(score, event, cluster = NULL, higher = TRUE, B = 1000L,
                       conf_level = 0.95, progress = NULL, seed = NULL) {
  .dmar_check_flag(higher, "higher")
  .dmar_check_conf_level(conf_level)
  tail <- (1 - conf_level)/2
  B <- .dmar_check_B(B, tail = tail, conf_level = conf_level)
  progress <- .check_progress(progress)
  .dmar_local_seed(seed)
  if (!is.numeric(score) || is.complex(score) || !is.null(dim(score)) ||
        any(is.infinite(score)) || !is.logical(event) || !is.null(dim(event)) ||
        length(event) != length(score)) {
    .dmar_refuse_argument(
      "Supply equally long numeric scores and logical event indicators.",
      arg = c("score", "event")
    )
  }
  clustered <- !is.null(cluster)
  if (clustered && (!is.atomic(cluster) || !is.null(dim(cluster)) || length(
    cluster
  ) != length(score))) {
    .dmar_refuse_argument("Supply one cluster ID per case.", arg = "cluster")
  }
  keep <- !is.na(score) & !is.na(event)
  if (clustered) keep <- keep & !is.na(cluster)
  event <- event[keep]
  score <- score[keep]
  if (!higher) score <- -score
  ev <- which(event)
  no <- which(!event)
  if (min(length(ev), length(no)) < 2) .dmar_refuse_argument(
    "At least two cases of each class are required.",
    arg = "event"
  )
  if (clustered) {
    sets <- split(seq_along(score), match(cluster[keep], unique(cluster[keep])))
    nunit <- length(sets)
    if (nunit < 2) .dmar_refuse_argument(
      "At least two independent clusters are required.",
      arg = "cluster"
    )
  } else {
    nunit <- length(score)
  }
  contrast <- function(x, y) {
    pp <- .dominance_placements(x, y)
    c(
      auc = pp$p_greater + 0.5*pp$p_tied, concordant = pp$p_greater,
      tied = pp$p_tied,
      discordant = pp$p_less
    )
  }
  point <- contrast(score[ev], score[no])
  pairs <- as.double(length(ev))*length(no)
  widths <- rep(NA_real_, B)
  .auc_sparse_warning(length(ev), round(pairs*point[["discordant"]]))
  for (b in seq_len(B)) {
    if (clustered) {
      take <- unlist(sets[sample.int(nunit, replace = TRUE)], use.names = FALSE)
      a <- take[event[take]]
      z <- take[!event[take]]
    } else {
      a <- ev[sample.int(length(ev), replace = TRUE)]
      z <- no[sample.int(length(no), replace = TRUE)]
    }
    if (length(a) && length(z)) widths[b] <- contrast(score[a], score[z])[[
      "auc"
    ]]
    .boot_progress(progress, b, B)
  }
  ok <- is.finite(widths)
  verdict <- .dmar_boot_settle(B, sum(ok),
    tail = tail, conf_level = conf_level,
    fun = "auc_pooled", quantity = "pooled AUC", dropped_because =
      "lacked an outcome class"
  )
  interval <- c(NA_real_, NA_real_)
  if (verdict$formed && diff(range(widths[ok])) > 0) {
    interval <- stats::quantile(widths[ok], c(tail, 1 - tail), names = FALSE)
  } else if (verdict$formed) {
    .dmar_warn(
      "All usable bootstrap AUCs coincide. Interval limits are unavailable.",
      "result_qualified"
    )
  }
  out <- data.frame(
    auc = point[["auc"]], ci_lower = interval[1], ci_upper = interval[2],
    n_event = length(ev), n_nonevent = length(no), concordant_pairs = round(
      pairs*point[["concordant"]]
    ),
    tied_pairs = round(pairs*point[["tied"]]), discordant_pairs = round(
      pairs*point[["discordant"]]
    ),
    sampling_units = nunit
  )
  attr(out, "n_missing") <- sum(!keep)
  attr(out, "resampling_unit") <- if (clustered) "whole cluster" else
    "case within outcome"
  .dmar_boot_attrs(.as_dmar_tbl(out, conf_level = conf_level), verdict)
}


.auc_sparse_warning <- function(n_event, discordant_pairs) {
  if (n_event < 10L) {
    .dmar_warn(
      paste0(
        "Fewer than ten events were observed. Coverage can fall below ",
        "the nominal level in sparse designs with a high population AUC. ",
        "Inspect the event count and the number of discordant pairs."
      ),
      "result_qualified",
      n_event = n_event, discordant_pairs = discordant_pairs
    )
  }
  invisible(NULL)
}
