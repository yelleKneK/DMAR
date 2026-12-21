test_that("nominal coefficients have the indicated sign, scale and margins", {
  m <- rbind(c(12, 48), c(22, 38))
  ind <- matrix(0, sum(m), 2)
  for (i in 1:2) for (j in 1:2) {
    index <- which(ind[, 1] == 0)[seq_len(m[i, j])]
    ind[index, ] <- rep(c(i, j), each = length(index))
  }
  p <- phi(m)
  expect_equal(p$value[2], stats::cor(ind[, 1], ind[, 2]))
  expect_equal(phi(m[, 2:1])$value[1:3], -rev(p$value[1:3]))
  r <- rbind(c(8, 4, 2), c(2, 5, 3), c(1, 3, 7))
  v <- suppressWarnings(cramers_V(r, ci_method = "noncentral_chisq"))
  q <- suppressWarnings(stats::chisq.test(r, correct = FALSE))
  expect_equal(v$value[2], sqrt(unname(q$statistic)/(sum(r)*2)))
  expect_equal(stats::pchisq(q$statistic, q$parameter,
                             ncp = sum(r)*2*v$value[3]^2), 0.025,
               tolerance = 1e-7, ignore_attr = TRUE)
  expect_error(cramers_V(rbind(c(0, 2), c(0, 3))),
               class = "dmar_argument_invalid")
  expect_error(phi(matrix(1, 3, 3)), class = "dmar_argument_invalid")
})

test_that("phi contains zero whenever Pearson's test retains independence", {
  # A sparse table whose delta-method interval alone excludes zero. The
  # reference limits come from an independent vectorized implementation of
  # the delta-method and null-variance intervals.
  m <- rbind(c(45, 11), c(4, 0))
  fit <- phi(m)
  pearson <- suppressWarnings(stats::chisq.test(m, correct = FALSE))
  expect_lt(unname(pearson$statistic), stats::qchisq(0.95, 1))
  expect_equal(fit$value[1:3], c(-0.1977177046, -0.1266293229, 0.2012452461),
               tolerance = 1e-8)
  expect_identical(attr(fit, "ci_method"), "multinomial_delta_null_variance")
})

test_that("Cramer's V agrees with Pearson statistics and Smithson intervals", {
  scores <- rbind(c(6, 14, 17, 9), c(30, 32, 17, 3))
  pearson <- suppressWarnings(stats::chisq.test(scores, correct = FALSE))
  # Smithson's school-sector example, pp. 40--41. Reference limits from
  # confintr::ci_cramersv() are rounded to its inversion precision.
  reference <- rbind(c(0.246188, 0.517626), c(0.223335, 0.544812),
                     c(0.183436, 0.598162))
  levels <- c(0.90, 0.95, 0.99)
  for (i in seq_along(levels)) {
    fit <- cramers_V(as.table(scores), conf_level = levels[i],
                     ci_method = "smithson")
    expect_identical(fit$term[2], "cramers_V")
    expect_equal(fit$value[2], sqrt(unname(pearson$statistic)/sum(scores)))
    expect_lt(max(abs(fit$value[c(1, 3)] - reference[i, ])), 1e-6)
    expect_identical(attr(fit, "ci_method"), "smithson")
    # Independently verify both adjusted endpoints in the defining tails.
    nc <- sum(scores)*fit$value[c(1, 3)]^2 - pearson$parameter
    prob <- stats::pchisq(unname(pearson$statistic), unname(pearson$parameter),
                          ncp = as.numeric(nc))
    expect_equal(prob, c(1 + levels[i], 1 - levels[i])/2, tolerance = 1e-8)
    tidy <- generics::tidy(fit)
    expect_equal(tidy$estimate[tidy$term == "cramers_V"], fit$value[2])
  }
  counts <- rbind(c(20, 15), c(18, 24))
  smithson <- cramers_V(counts, ci_method = "smithson")
  expect_equal(smithson$value[1:2], c(0, 0.142277598306), tolerance = 1e-10)
  expect_lt(abs(smithson$value[3] - 0.382976459212), 1e-6)
  # The default direct upper limit solves the one-df noncentral CDF, written
  # as normal probabilities of a shifted root.
  fit <- cramers_V(counts)
  expect_identical(attr(fit, "ci_method"), "noncentral_chisq")
  expect_equal(fit$value[1:2], c(0, 0.142277598306), tolerance = 1e-10)
  root_chisq <- sqrt(sum(counts))*fit$value[2]
  shift <- sqrt(sum(counts))*fit$value[3]
  expect_equal(stats::pnorm(root_chisq - shift) -
                 stats::pnorm(-root_chisq - shift), 0.025, tolerance = 1e-8)
  expect_lt(fit$value[3], smithson$value[3])
  expect_no_warning(cramers_V(counts))
  expect_equal(cramers_V(as.data.frame(counts))$value, fit$value)
  expect_equal(cramers_V(stats::chisq.test(counts))$value, fit$value)
  jt <- as.data.frame(as.table(counts))
  raw <- jt[rep(seq_len(nrow(jt)), jt$Freq), 1:2]
  raw[nrow(raw) + 1L, ] <- NA
  expect_equal(cramers_V(data = raw)$value, fit$value)
  expect_error(cramers_V(counts, data = raw), class = "dmar_argument_invalid")
  expect_error(cramers_V(data = jt), class = "dmar_argument_invalid")
  expect_error(cramers_V(stats::chisq.test(c(20, 30))),
               class = "dmar_argument_invalid")
  for (invalid in list("s", "unknown", c("smithson", "noncentral_chisq"), NA)) {
    expect_error(cramers_V(counts, ci_method = invalid),
                 class = "dmar_argument_invalid")
  }
  # The reference clips an upper limit to one, including when inversion
  # has no nonnegative upper root at exact independence.
  expect_equal(cramers_V(rbind(c(97, 3), c(3, 97)),
                         ci_method = "smithson")$value[3], 1)
  independent <- matrix(25000, 2, 2)
  expect_warning(null <- cramers_V(independent, ci_method = "smithson"),
                 class = "dmar_nc_upper_unavailable")
  expect_equal(null$value[1:3], c(0, 0, 1))
  direct <- cramers_V(independent)
  expect_identical(attr(direct, "ci_method"), "simultaneous_binomial")
  expect_lt(direct$value[3], 0.04)
})

test_that("Smithson roots hold at the boundary and for large statistics", {
  counts <- rbind(c(17, 15), c(15, 17))
  chisq <- unname(stats::chisq.test(counts, correct = FALSE)$statistic)
  level <- 1 - 2*stats::pchisq(chisq, df = 1)
  smithson <- function(...) cramers_V(..., ci_method = "smithson")
  expect_warning(no_root <- smithson(counts, level - 1e-8),
                 class = "dmar_nc_upper_unavailable")
  expect_equal(no_root$value[3], 1)
  expect_equal(smithson(counts, level)$value[3], sqrt(1/sum(counts)))
  expect_gt(smithson(counts, level + 1e-8)$value[3], sqrt(1/sum(counts)))
  # At one df the noncentral statistic is the square of a shifted standard
  # normal. This gives an independent CDF even for very large statistics.
  for (m in list(rbind(c(30, 12), c(18, 24)),
                 rbind(c(2300000, 200000), c(200000, 2300000)))) {
    level <- if (sum(m) < 100) 0.10 else 0.95
    fit <- smithson(m, level)
    root_chisq <- sqrt(unname(stats::chisq.test(m, correct = FALSE)$statistic))
    shifts <- sqrt(sum(m)*fit$value[c(1, 3)]^2 - 1)
    cdf <- stats::pnorm(root_chisq - shifts) -
      stats::pnorm(-root_chisq - shifts)
    expect_equal(cdf, c(1 + level, 1 - level)/2, tolerance = 1e-8)
  }
})

test_that("ordinal effects and their standard errors match independent pairs", {
  m <- rbind(c(8, 4, 2), c(2, 5, 3), c(1, 3, 7))
  p <- c(m)/sum(m)
  pairs <- function(p, gamma) {
    idx <- as.matrix(expand.grid(row = 1:3, col = 1:3))
    s <- sign(outer(idx[, 1], idx[, 1], "-"))
    t <- sign(outer(idx[, 2], idx[, 2], "-"))
    weights <- outer(p, p)
    sum(weights*s*t)/sum(weights*if (gamma) abs(s*t) else abs(s))
  }
  for (gamma in c(TRUE, FALSE)) {
    ref <- pairs(p, gamma)
    f <- if (gamma) goodman_kruskal_gamma else somers_d
    out <- f(m)
    expect_equal(out$value[2], ref, tolerance = 1e-12)
    # Differential over contamination of each multinomial cell.
    delta <- 1e-6
    influence <- vapply(seq_along(p), function(i) {
      d <- as.numeric(seq_along(p) == i) - p
      (pairs(p + delta*d, gamma) - pairs(p - delta*d, gamma))/(2*delta)
    }, 0)
    expect_equal(out$value[4], sqrt(sum(p*influence^2)/sum(m)),
                 tolerance = 1e-8)
    expect_equal(f(m[, 3:1])$value[1:3], -rev(out$value[1:3]),
                 tolerance = 1e-12)
  }
  expect_false(isTRUE(all.equal(somers_d(m)$value[2], somers_d(t(m))$value[2])))
})

test_that("perfect contingency tables give bounded, nondegenerate intervals", {
  m <- diag(c(12, 12))
  for (f in list(phi, goodman_kruskal_gamma, somers_d)) {
    fit <- f(m)
    expect_equal(fit$value[2:3], c(1, 1), tolerance = 1e-12)
    expect_true(fit$value[1] >= -1 && fit$value[1] < 1)
    expect_match(attr(fit, "ci_method"), "^simultaneous_binomial")
    reflected <- f(m[, 2:1])
    expect_equal(reflected$value[1:2], c(-1, -1), tolerance = 1e-12)
    expect_true(reflected$value[3] > -1 && reflected$value[3] <= 1)
  }
})

test_that("one-sided and unequal Cramer limits invert their allocated tails", {
  tab <- rbind(c(30, 12), c(18, 24))
  q <- sqrt(unname(stats::chisq.test(tab, correct = FALSE)$statistic))
  for (method in c("noncentral_chisq", "smithson")) {
    for (areas in list(c(0.10, 0), c(0, 0.05), c(0.12, 0.03))) {
      ans <- cramers_V(tab, alpha_lower = areas[1], alpha_upper = areas[2],
                       ci_method = method)
      expect_equal(attr(ans, "tail_areas"),
                   c(lower = areas[1], upper = areas[2]))
      expect_equal(unique(ans$alpha_lower), areas[1])
      expect_equal(unique(ans$alpha_upper), areas[2])
      limits <- ans$value[c(1, 3)]
      asked <- areas > 0
      expect_equal(limits[!asked], c(0, 1)[!asked])
      shift <- sqrt(sum(tab)*limits[asked]^2 - (method == "smithson"))
      prob <- stats::pnorm(q - shift) - stats::pnorm(-q - shift)
      expect_equal(prob, c(1 - areas[1], areas[2])[asked], tolerance = 1e-8)
    }
  }
  expect_error(
    cramers_V(tab, conf_level = 0.90, alpha_lower = 0, alpha_upper = 0.05),
    class = "dmar_argument_invalid"
  )
  expect_error(cramers_V(tab, alpha_lower = 0.05),
               class = "dmar_argument_invalid")
  expect_error(cramers_V(tab, B = 2000), class = "dmar_argument_invalid")
})

test_that("multinomial percentile limits reproduce case statistics", {
  tab <- rbind(c(30, 9, 10), c(8, 14, 29))
  n <- sum(tab)
  cells <- as.data.frame(as.table(tab))
  expanded <- cells[rep(seq_len(nrow(cells)), cells$Freq), 1:2]
  withr::local_seed(780)
  state <- .Random.seed
  B <- 3000L
  fit <- cramers_V(tab, ci_method = "percentile", B = B, seed = 4)
  expect_identical(.Random.seed, state)
  expect_equal(cramers_V(data = expanded, ci_method = "percentile", B = B,
                         seed = 4)$value, fit$value)
  expect_equal(attr(fit, "B_used"), B)
  expect_equal(attr(fit, "n_dropped"), 0L)
  sim <- withr::with_seed(4, stats::rmultinom(B, n, as.numeric(tab)/n))
  statistic <-
    function(m) unname(stats::chisq.test(m, correct = FALSE)$statistic)
  reps <- apply(sim, 2, function(v) suppressWarnings(statistic(matrix(v, 2))))
  cuts <- stats::quantile(reps, c(0.025, 0.975), names = FALSE)
  expect_equal(fit$value[c(1, 3)], sqrt(cuts/n), tolerance = 1e-10)
  upper <- cramers_V(tab, ci_method = "percentile", B = 500, seed = 4,
                     alpha_lower = 0, alpha_upper = 0.05)
  expect_equal(upper$value[1], 0)
  expect_warning(
    boundary <- cramers_V(diag(c(15, 15)), ci_method = "percentile",
                          B = 500, seed = 2),
    class = "dmar_result_qualified"
  )
  expect_true(all(is.na(boundary$value[c(1, 3)])))
  independent <- cramers_V(matrix(25, 2, 2), ci_method = "percentile",
                           B = 500, seed = 4)
  expect_equal(independent$value[1:2], c(0, 0))
  expect_gt(independent$value[3], 0)
})


test_that(
  "bootstrap failures retain the original table dimensions and counts",
  {
    tab <- rbind(c(1, 0), c(2, 7))
    fit <- suppressWarnings(cramers_V(tab, ci_method = "percentile", B = 500,
                                      seed = 77))
    counts <- withr::with_seed(77, stats::rmultinom(500, 10, as.numeric(tab)))
    ok <- apply(counts, 2, function(column) {
      m <- matrix(column, 2, 2)
      min(rowSums(m), colSums(m)) > 0
    })
    expect_gt(sum(!ok), 0L)
    expect_identical(attr(fit, "B_used"), sum(ok))
    expect_identical(attr(fit, "n_dropped"), sum(!ok))
  }
)
