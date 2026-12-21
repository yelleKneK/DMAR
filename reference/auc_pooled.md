# Pooled AUC With Independent Cases or Clusters

Estimate the probability that an event has a higher score than a
non-event, giving half credit to a tie. Scores from all included cases
are pooled.

## Usage

``` r
auc_pooled(
  score,
  event,
  cluster = NULL,
  higher = TRUE,
  B = 1000L,
  conf_level = 0.95,
  progress = NULL,
  seed = NULL
)
```

## Arguments

- score:

  Numeric scores, with direction specified by `higher`.

- event:

  Logical event status. `TRUE` indicates the positive class.

- cluster:

  Optional independent cluster IDs. Supplied clusters are sampled as
  whole units. Cases within a cluster can be dependent.

- higher:

  Logical. Are larger scores more indicative of the event?

- B:

  Number of attempted bootstrap samples.

- conf_level:

  Nominal level of the pointwise percentile interval.

- progress:

  Optional callback with attempted and total resamples.

- seed:

  Optional seed preserving the caller's random stream.

## Value

One row with the AUC, interval, event and non-event counts, counts of
concordant, tied and discordant pairs, and the number of independent
sampling units. Missing records and resampling counts are available as
attributes.

## Details

The target compares two draws from the size-weighted, pooled event and
non-event score distributions. Every observed positive-negative pair
contributes, including pairs in the same cluster. This differs from
averaging a separate AUC for each cluster. The bootstrap samples
observed clusters with replacement, preserving every case of each
sampled cluster. Without cluster IDs it resamples independent cases
within outcome class, conditioning on the observed class sizes. A
cluster sample lacking one class has no AUC and is counted as a failure.

Small event counts can give poor interval coverage. In a ranking
calibration with population AUC .95 and fewer than ten relevant
passages, the median coverage of a nominal .95 placement-based interval
was .82. Those values describe the evaluated designs. Bootstrap
intervals can also be unstable with few independent clusters or scarce
score reversals.

## See also

[`auc_by_cluster`](https://yelleknek.github.io/DMAR/reference/auc_by_cluster.md),
[`auc_difference`](https://yelleknek.github.io/DMAR/reference/auc_difference.md)

## Examples

``` r
set.seed(5)
scores <- rnorm(80)
auc_pooled(scores, rep(c(TRUE, FALSE), 40), B = 400, seed = 31)
#>  auc   ci_lower ci_upper n_event n_nonevent concordant_pairs tied_pairs
#>  0.496 0.376    0.638    40      40         794              0         
#>  discordant_pairs sampling_units
#>  806              80            
#> 
#> Confidence level: 95%
#> 
#> Bootstrap: 400 replications, 400 used (0 dropped; at least 400 must be requested)
```
