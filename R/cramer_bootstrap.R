# Evaluate Pearson statistics in columns of multinomial counts, preserving the
# original table dimensions. Empty margins give an undefined statistic.
.cramer_draw_chisq <- function(draws, rows, columns, n) {
  row_counts <- rowsum(draws, rows, reorder = FALSE)
  col_counts <- rowsum(draws, columns, reorder = FALSE)
  result <- numeric(ncol(draws))
  for (j in seq_along(rows)) {
    expected <- (row_counts[rows[j], ]/n)*col_counts[columns[j], ]
    result <- result + (draws[j, ] - expected)^2/expected
  }
  result
}

.cramer_bootstrap <- function(counts, observed, df, k, tails, B, seed) {
  n <- sum(counts)
  if (n > .Machine$integer.max) {
    .dmar_refuse_argument(
      "Multinomial resampling requires N within the integer range.",
      arg = "counts"
    )
  }
  alpha <- c(tails$alpha_lower, tails$alpha_upper)
  asked <- alpha > 0
  probs <- c(alpha[1L], 1 - alpha[2L])
  tail <- min(alpha[asked], 1 - alpha[asked])
  what <- if (!all(asked)) {
    "bound"
  } else if (alpha[1L] == alpha[2L]) {
    "interval"
  } else {
    "limits"
  }
  B <- .dmar_check_B(B, tail = tail, conf_level = tails$conf_level, what = what,
                     position = if (!all(asked)) probs[asked])
  .dmar_local_seed(seed)
  rows <- rep(seq_len(nrow(counts)), ncol(counts))
  columns <- rep(seq_len(ncol(counts)), each = nrow(counts))
  draws <- numeric(B)
  batch <- max(1L, min(B, floor(1000000/length(counts))))
  for (start in seq(1, B, by = batch)) {
    subset <- seq(start, min(B, start + batch - 1))
    samples <- stats::rmultinom(length(subset), n, as.numeric(counts)/n)
    draws[subset] <- .cramer_draw_chisq(samples, rows, columns, n)
  }
  usable <- draws[is.finite(draws)]
  verdict <- .dmar_boot_settle(
    B, length(usable), tail = tail, conf_level = tails$conf_level,
    fun = "cramers_V", quantity = "Pearson's statistic",
    dropped_because = "had an empty margin", what = what, signal = FALSE
  )
  limits <- c(0, 1)
  limits[asked] <- NA_real_
  if (verdict$formed) {
    # A deterministic association has a degenerate empirical bootstrap.
    if (diff(range(usable)) <= 64*.Machine$double.eps*max(1, observed)) {
      .dmar_warn(
        "The bootstrap statistics coincide. Interval limits are unavailable.",
        "result_qualified"
      )
    } else {
      cutoffs <- stats::quantile(usable, probs[asked], names = FALSE)
      lambda <- pmax(0, cutoffs - df)
      limits[asked] <- pmin(1, sqrt((lambda + df)/(n*k)))
      p_value <- stats::pchisq(observed, df, lower.tail = FALSE)
      if (asked[1L] && (lambda[1L] == 0 || p_value >= alpha[1L])) {
        limits[1L] <- 0
      }
    }
  }
  .dmar_boot_signal(verdict)
  list(limits = limits, verdict = verdict)
}
