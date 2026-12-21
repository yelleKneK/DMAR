# The noncentral chi-square and F laws mix central distributions with
# Poisson(ncp/2) weights. For a small requested tail, bound the omitted
# probability relative to that tail and sum positive terms on the log scale.
.dmar_ncp_log_mixture <- function(ncp, target, log_component) {
  if (ncp == 0) {
    return(log_component(0))
  }
  mean <- ncp/2
  log_cutoff <- log(target) + log(1e-14)
  lo <- stats::qpois(log_cutoff, mean, log.p = TRUE)
  hi <- stats::qpois(log_cutoff, mean, lower.tail = FALSE, log.p = TRUE)
  if (!is.finite(hi) || !is.finite(lo) || hi - lo > 250000) {
    .dmar_refuse(
      c(
        "The requested noncentral tail requires more than 250001 Poisson ",
        "terms to evaluate at this noncentrality."
      ),
      "computation_failed"
    )
  }
  j <- seq(lo, hi, by = 1)
  terms <- stats::dpois(j, mean, log = TRUE) + log_component(j)
  peak <- max(terms)
  if (peak == -Inf) {
    return(peak)
  }
  peak + log(sum(exp(terms - peak)))
}

.dmar_nchisq_log_tail <- function(x, df, ncp, lower, target) {
  if (ncp == 0) {
    return(stats::pchisq(x, df, lower.tail = lower, log.p = TRUE))
  }
  if (target >= 1e-4) {
    return(log(.pchisq_nc(x, df, ncp, lower_tail = lower)))
  }
  .dmar_ncp_log_mixture(ncp, target, function(j) {
    stats::pchisq(x, df + 2*j, lower.tail = lower, log.p = TRUE)
  })
}

# The incomplete beta recurrence I_z(a,b) - I_z(a+1,b) is positive.
# Accumulate these differences from the end with the smaller probability,
# so a large noncentrality needs only one central beta probability per tail.
.dmar_ncf_beta_terms <- function(log_odds, a, b, j, lower) {
  lo <- j[1L]
  hi <- j[length(j)]
  z <- stats::plogis(log_odds)
  complement <- stats::plogis(-log_odds)
  if (z == 0 || complement == 0) {
    .dmar_refuse(
      base::c(
        "The positive beta argument for this F tail is below numerical ",
        "precision."
      ),
      "computation_failed"
    )
  }
  endpoint <- if (lower) hi else lo
  # Evaluate the smaller argument directly even when z rounds to 1.
  near_one <- log_odds > 0
  start <- if (near_one) {
    stats::pbeta(complement, b, a + endpoint, lower.tail = !lower)
  } else {
    stats::pbeta(z, a + endpoint, b, lower.tail = lower)
  }
  k <- j[-length(j)]
  center <- max(lo, min(hi - 1, ceiling((z*b - 1)/complement - a)))
  log_density <- if (near_one) {
    stats::dbeta(complement, b, a + center, log = TRUE)
  } else {
    stats::dbeta(z, a + center, b, log = TRUE)
  }
  max_diff <- exp(log_density + log(z) + log(complement) - log(a + center))
  # If even the largest increment underflows, all these central beta
  # probabilities agree to the precision needed for an ordinary tail.
  if (max_diff == 0) {
    return(log(start))
  }
  # The ratio of consecutive differences is z*(a+b+k)/(a+k+1).
  # Work outwards from its mode, keeping all differences at most the peak.
  r <- log1p((b - 1 - complement*(a + b + k))/(a + k + 1))
  left <- r[k < center]
  right <- r[k >= center & k < hi - 1]
  delta <- max_diff*exp(c(-rev(cumsum(rev(left))), 0, cumsum(right)))
  components <- if (lower) {
    start + c(rev(cumsum(rev(delta))), 0)
  } else {
    start + c(0, cumsum(delta))
  }
  log(pmin(1, components))
}

.dmar_ncf_log_tail <- function(x, df_1, df_2, ncp, lower, target) {
  if (ncp == 0) {
    return(stats::pf(x, df_1, df_2, lower.tail = lower, log.p = TRUE))
  }
  if (is.infinite(df_2)) {
    return(.dmar_nchisq_log_tail(df_1*x, df_1, ncp, lower, target))
  }
  # The ordinary noncentral beta approximation in pf() can lose
  # convergence for large noncentralities even at a 2.5 percent tail.
  if (target >= 1e-4 && ncp <= 1e5) {
    return(stats::pf(x, df_1, df_2, ncp, lower.tail = lower, log.p = TRUE))
  }
  # Use the smaller beta argument so that rounding cannot turn it into one.
  log_odds <- log(x) + log(df_1) - log(df_2)
  if (target >= 1e-4) {
    return(.dmar_ncp_log_mixture(ncp, target, function(j) {
      .dmar_ncf_beta_terms(log_odds, df_1/2, df_2/2, j, lower)
    }))
  }
  z <- stats::plogis(-abs(log_odds))
  .dmar_ncp_log_mixture(ncp, target, function(j) {
    if (log_odds > 0) {
      stats::pbeta(z, df_2/2, df_1/2 + j, lower.tail = !lower, log.p = TRUE)
    } else {
      stats::pbeta(z, df_1/2 + j, df_2/2, lower.tail = lower, log.p = TRUE)
    }
  })
}

.dmar_check_ncp_options <- function(alpha_lower, alpha_upper, tol) {
  tails <- list(alpha_lower = alpha_lower, alpha_upper = alpha_upper)
  for (nm in names(tails)) {
    x <- tails[[nm]]
    if (!is.null(x) && (!is.numeric(x) || length(x) != 1L ||
                          !is.null(dim(x)) || !is.finite(x))) {
      .dmar_refuse_argument(c("'", nm, "' must be one finite probability."),
        arg = nm
      )
    }
  }
  if (!is.numeric(tol) || length(tol) != 1L || !is.null(dim(tol)) ||
        !is.finite(tol) || tol <= 0) {
    .dmar_refuse_argument("'tol' must be a single finite positive number.",
      arg = "tol"
    )
  }
}
