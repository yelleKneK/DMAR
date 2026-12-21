# Within-Cluster ROC Areas for One or Two Scoring Rules

Estimate the area under the ROC curve (AUC) separately in each cluster.
Comparing an event and a non-event within the same cluster gives one
point for correct ordering and half a point for a tie. Each cluster can
then be given equal weight in an average, often called the macro AUC.

## Usage

``` r
auc_by_cluster(
  score,
  event,
  cluster,
  min_per_class = 2L,
  higher = TRUE,
  score_2 = NULL
)
```

## Arguments

- score:

  Numeric scores, one per observation.

- event:

  Logical outcomes. `TRUE` identifies an event.

- cluster:

  Cluster IDs, one per observation.

- min_per_class:

  Minimum complete observations in each outcome class for an included
  cluster. The default is two. Setting this to one admits clusters with
  a single event or non-event for a descriptive AUC.

- higher:

  Logical. If `TRUE`, a larger score indicates an event. The direction
  applies to both scores. Reverse the sign of one score before the call
  if the two scoring rules have opposite directions.

- score_2:

  Optional second score measured on the same observations. Both AUCs and
  their first-minus-second difference use the same cases.

## Value

A `dmar_tbl` with one row per observed, nonmissing cluster ID in order
of first appearance. Columns give the cluster ID, complete event and
non-event counts, the number of rows with missing outcomes or scores,
inclusion status, the exclusion reason and the AUC. When a second score
is supplied, `auc_2` and `difference` are also returned. Areas and
differences are missing for ineligible clusters. Attributes give the
number of records with missing cluster IDs (`n_missing_cluster`), counts
of excluded clusters by reason (`exclusions`), the threshold
(`min_per_class`) and score direction (`higher`).

## Details

The equal-weight mean estimates average within-cluster ranking accuracy
among clusters meeting the specified inclusion rule under the
observation and missing-data process. Changing the rule can change the
target population. A pooled AUC also compares scores from different
clusters and gives greater weight to larger classes. For example, a
shift in one site's score scale can change the pooled AUC while leaving
each site's within-site ordering intact.

For independently sampled, identically distributed clusters, the usual
one-sample t interval on the eligible AUCs gives a large-sample interval
for their population mean. Use the within-cluster differences for the
paired comparison. The degrees of freedom are the number of included
clusters minus one. Few clusters, highly skewed scores across clusters,
or zero empirical variation can make normal-theory inference unreliable.
A single cluster supports a descriptive estimate. For planning, the
sampling unit in
[`ss_aipe_mean`](https://yelleknek.github.io/DMAR/reference/ss_aipe_mean.md)
is an eligible cluster.

## References

Hanley, J. A., & McNeil, B. J. (1982). The meaning and use of the area
under a receiver operating characteristic (ROC) curve. *Radiology, 143*,
29–36.
[doi:10.1148/radiology.143.1.7063747](https://doi.org/10.1148/radiology.143.1.7063747)

## See also

[`auc_pooled`](https://yelleknek.github.io/DMAR/reference/auc_pooled.md),
[`auc_difference`](https://yelleknek.github.io/DMAR/reference/auc_difference.md),
[`vargha_delaney_A`](https://yelleknek.github.io/DMAR/reference/vargha_delaney_A.md)

## Examples

``` r
set.seed(42)
site <- rep(seq_len(30), each = 8)
event <- rep(rep(c(FALSE, TRUE), each = 4), 30)
score <- rnorm(length(event), mean = event)
score_2 <- score + rnorm(length(event), sd = 0.5)
by_site <- auc_by_cluster(score, event, site, score_2 = score_2)
areas <- by_site$auc[by_site$included]
changes <- by_site$difference[by_site$included]
mean(areas)
#> [1] 0.76875
stats::t.test(areas)$conf.int
#> [1] 0.6967134 0.8407866
#> attr(,"conf.level")
#> [1] 0.95
stats::t.test(changes)$conf.int
#> [1] -0.01749799  0.06333132
#> attr(,"conf.level")
#> [1] 0.95
```
