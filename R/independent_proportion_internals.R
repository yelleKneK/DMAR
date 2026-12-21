# Every table is oriented the same way: groups in rows, event first.
.binary_counts <- function(counts, successes, n_per_group) {
  if (is.null(counts)) {
    valid <- is.numeric(successes) && is.numeric(n_per_group) &&
      length(successes) == 2L && length(n_per_group) == 2L &&
      all(is.finite(c(successes, n_per_group))) &&
      all(successes == floor(successes)) && all(successes >= 0) &&
      all(n_per_group == floor(n_per_group)) && all(n_per_group >= 1) &&
      all(successes <= n_per_group)
    if (!valid) {
      .dmar_refuse_argument(c("Give two event counts and their positive ",
                              "group sizes, or a two-by-two count table."),
                            arg = c("successes", "n_per_group"))
    }
    counts <- cbind(successes, n_per_group - successes)
  } else if (!is.null(successes) || !is.null(n_per_group)) {
    .dmar_refuse_argument("Supply one form of the counts at a time.",
                          arg = c("counts", "successes", "n_per_group"))
  }
  .contingency_counts(counts, binary = TRUE)
}

.contingency_counts <- function(counts, binary = FALSE) {
  if (is.data.frame(counts)) counts <- as.matrix(counts)
  if (!is.matrix(counts) || !is.numeric(counts) ||
        any(dim(counts) < 2L) || (binary && any(dim(counts) != 2L)) ||
        any(!is.finite(counts)) || any(counts < 0) ||
        any(counts != floor(counts)) || sum(counts) > 2^53 ||
        any(rowSums(counts) == 0) ||
        (!binary && any(colSums(counts) == 0))) {
    .dmar_refuse_argument(c("Give a ", if (binary) "two-by-two" else "numeric",
                            " table of whole nonnegative counts with ",
                            "positive analyzed margins."),
                          arg = "counts")
  }
  storage.mode(counts) <- "double"
  unname(counts)
}

# Wilson (1927) bounds, including exact boundaries when p is 0 or 1.
.wilson_prop_bounds <- function(p, n, z) {
  den <- 1 + z^2/n
  ctr <- (p + z^2/(2*n))/den
  hw <- z*sqrt(p*(1 - p)/n + z^2/(4*n^2))/den
  list(lower = ifelse(p == 0, 0, pmax(0, ctr - hw)),
       upper = ifelse(p == 1, 1, pmin(1, ctr + hw)))
}

# Newcombe (1998), method 10. The caller chooses the direction by group order.
.newcombe_bounds <- function(p1, p2, l1, u1, l2, u2) {
  d <- p1 - p2
  list(lower = d - sqrt((p1 - l1)^2 + (u2 - p2)^2),
       upper = d + sqrt((u1 - p1)^2 + (p2 - l2)^2))
}

.rd_bounds <- function(p1, p2, n1, n2, z) {
  first <- .wilson_prop_bounds(p1, n1, z)
  second <- .wilson_prop_bounds(p2, n2, z)
  .newcombe_bounds(p1, p2, first$lower, first$upper,
                   second$lower, second$upper)
}

# Under the null p_a = r*p_b, q maximizes the two binomial likelihoods.
# Exchange groups when r > 1 so the quadratic and its root stay scaled.
.rr_score <- function(log_ratio, x, n) {
  if (log_ratio > 0) {
    x <- rev(x)
    n <- rev(n)
  }
  r <- exp(-abs(log_ratio))
  b <- r*(n[1L] + x[2L]) + n[2L] + x[1L]
  disc <- max(0, b^2 - 4*r*sum(n)*sum(x))
  q <- min(1, 2*sum(x)/(b + sqrt(disc)))
  variance_per_r <- q*(1 - r*q)/n[1L] + r*q*(1 - q)/n[2L]
  if (x[1L] == 0 && variance_per_r > 0) {
    return(r*(x[2L]/n[2L])^2/variance_per_r)
  }
  variance <- r*variance_per_r
  delta <- x[1L]/n[1L] - r*x[2L]/n[2L]
  if (variance == 0) return(if (delta == 0) 0 else Inf)
  delta^2/variance
}

.rr_bounds <- function(x, n, z) {
  if (sum(x) == 0) return(c(0, Inf))
  p <- x/n
  center <- if (p[1L] == 0) -745 else if (p[2L] == 0) {
    745
  } else {
    log(p[1L]/p[2L])
  }
  score <- function(t) .rr_score(t, x, n) - z^2
  lower <- if (x[1L] == 0) {
    0
  } else {
    exp(stats::uniroot(score, c(-745, center), tol = 1e-12)$root)
  }
  upper <- if (x[2L] == 0) {
    Inf
  } else {
    exp(stats::uniroot(score, c(center, 745), tol = 1e-12)$root)
  }
  c(lower, upper)
}

.binary_effect_table <- function(term, estimate, lower, upper, counts, level) {
  n <- rowSums(counts)
  .as_dmar_tbl(data.frame(
    term = c("ci_lower", term, "ci_upper", "successes_1", "n_1",
             "successes_2", "n_2"),
    value = c(lower, estimate, upper, counts[1L, 1L], n[1L],
              counts[2L, 1L], n[2L])
  ), conf_level = level)
}
