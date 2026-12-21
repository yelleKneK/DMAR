# The cluster id vector is separate from the item columns. Only identified
# independent groups are sampled. Every analyzed row in each selected
# group is included with the same multiplicity.
.cluster_boot_check <- function(cluster, n, method) {
  if (is.null(cluster)) return(invisible(NULL))
  if (length(method) != 1L || !method %in%
        c("percentile", "bca", "bootstrap_se", "bootstrap_se_logistic")) {
    .dmar_refuse_argument(
      "Select a bootstrap interval method when supplying clusters.",
      arg = "ci_method"
    )
  }
  if (length(n) != 1L || !(is.numeric(cluster) || is.character(cluster) ||
                             is.factor(cluster)) || !is.null(dim(cluster)) ||
        length(cluster) != n || anyNA(cluster) ||
        (is.numeric(cluster) && any(!is.finite(cluster)))) {
    .dmar_refuse_argument(
      "Supply one nonmissing cluster identifier per input row.",
      arg = "cluster"
    )
  }
}

.cluster_boot_point <- function(data, blocks, point_fn) {
  force(data)
  force(blocks)
  force(point_fn)
  function(units) {
    rows <- unlist(blocks[units[[1L]]], use.names = FALSE)
    point_fn(data[rows, , drop = FALSE])
  }
}

# Single-level lavaan objects carrying a cluster-robust covariance matrix
# store membership for the design clusters in the second entry of Lp.
# lavInspect(fit, "cluster.idx") selects level 1 on a single-level fit
# in lavaan 0.7-3 (and returns one universal cluster).
.cluster_fit_rows <- function(fit, cluster, pool_n) {
  if (is.null(cluster)) return(NULL)
  raw <- lavaan::lavInspect(fit, "data")
  .cluster_boot_check(cluster, nrow(raw), "percentile")
  stored <- lavaan::lavInspect(fit, "cluster")
  if (length(stored)) {
    membership <- tryCatch(fit@Data@Lp[[1L]][["cluster.idx"]][[2L]],
      error = function(e) NULL
    )
    if (length(membership) != nrow(raw) ||
      !identical(
        match(cluster, unique(cluster)),
        match(membership, unique(membership))
      )) {
      .dmar_refuse_argument(
        "Supplied cluster memberships differ from the fitted design.",
        arg = "cluster"
      )
    }
  }
  keep <- rowSums(!is.na(raw)) > 0L
  if (sum(keep) != pool_n) {
    .dmar_refuse_argument(
      "Cluster ids could not be aligned to the fitted rows.",
      arg = "cluster"
    )
  }
  cluster[keep]
}
