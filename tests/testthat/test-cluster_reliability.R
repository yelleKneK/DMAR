local_small_B()

test_that(
  "raw reliability draws whole unequal clusters after missing-row selection",
  {
    skip_if_not_installed("boot")
    skip_if_not_installed("lavaan")
    withr::local_seed(113L)
    ids <- rep(sample(letters[1:18]), times = rep(6:11, 3))
    data <- matrix(rnorm(length(ids)*5L), ncol = 5L) +
      rnorm(length(ids)) + rnorm(18L)[match(ids, unique(ids))]
    data <- as.data.frame(data)
    data[[1L]][2L] <- NA_real_
    rows <- which(stats::complete.cases(data))
    blocks <- split(rows, factor(ids[rows], levels = unique(ids[rows])))
    units <- data.frame(cluster = seq_along(blocks))
    hand <- withr::with_seed(113L, boot::boot(units, function(d, i) {
      x <- data[unlist(blocks[d$cluster[i]], use.names = FALSE), ]
      S <- stats::cov(x)
      (ncol(x)/(ncol(x) - 1))*(1 - sum(diag(S))/sum(S))
    }, R = 12L))
    run <- function(fun, ...) {
      suppressWarnings(fun(
        data = data, cluster = ids,
        missing = "listwise", ci_method = "percentile",
        B = 12L, seed = 113L, ...
      ))
    }
    result <- run(reliability_alpha)
    counts <- attr(result, "bootstrap")
    expect_equal(counts$t, as.numeric(hand$t))
    expect_identical(counts$cluster_sizes, unname(lengths(blocks)))
    expect_identical(counts$n_clusters, length(blocks))
    expect_identical(counts$resampling_unit, "cluster")
    expect_identical(
      run(reliability_alpha, progress = function(...) TRUE),
      result
    )
    for (fun in list(reliability_omega, reliability_H)) {
      r <- run(fun)
      expect_identical(attr(r, "bootstrap")$cluster_sizes, unname(lengths(
        blocks
      )))
    }
    binary <- as.data.frame((data > 0)*1L)
    kr <- suppressWarnings(reliability_kr20(binary,
      cluster = ids,
      ci_method = "percentile", B = 12L, seed = 113L
    ))
    expect_equal(attr(kr, "bootstrap")$cluster_sizes, unname(lengths(blocks)))
    categorical <- suppressWarnings(reliability_omega_categorical(binary,
      cluster = ids, ci_method = "percentile", missing = "listwise", B = 12L,
      seed = 113L
    ))
    expect_equal(attr(categorical, "bootstrap")$cluster_sizes, unname(lengths(
      blocks
    )))
    expect_error(reliability_alpha(data, cluster = ids, ci_method = "feldt"),
      class = "dmar_argument_invalid"
    )
    expect_error(run(reliability_alpha, ncpus = 0),
      class = "dmar_argument_invalid"
    )
    expect_error(
      reliability_alpha(data,
        cluster = ids[-1],
        ci_method = "percentile"
      ),
      class = "dmar_argument_invalid"
    )
  }
)

test_that("whole-cluster BCa leaves one cluster out", {
  withr::local_seed(113L)
  id <- rep(1:14, each = 4)
  dat <- data.frame(x = stats::rnorm(length(id), mean = id/10))
  fit <- suppressWarnings(DMAR:::.bootstrap_ci(dat, function(x) mean(x$x),
    B = 12L, conf_level = 0.80, kind = "bca", seed = 113L, cluster = id
  ))
  expect_identical(fit$bootstrap$n_clusters, 14L)
  expect_identical(fit$bootstrap$jackknife$attempted, 14L)
})

test_that("cluster ids on a supplied fit must match the fitted design", {
  skip_if_not_installed("lavaan")
  data <- lavaan::HolzingerSwineford1939
  ids <- rep(seq_len(42L), length.out = nrow(data))
  data$study <- ids
  data$x4[1:3] <- NA
  fit <- lavaan::cfa("f =~ x4+x5+x6", data, cluster = "study", std.lv = TRUE)
  analyzed <- lavaan::lavInspect(fit, "case.idx")
  meta <- ids[analyzed]
  expected <- .cluster_fit_rows(fit, meta, length(analyzed))
  expect_identical(expected, meta)
  changed <- meta
  changed[1L] <- meta[2L]
  expect_error(.cluster_fit_rows(fit, changed, length(analyzed)),
    class = "dmar_argument_invalid"
  )
  renamed <- paste0("cluster ", meta)
  expect_identical(.cluster_fit_rows(fit, renamed, length(analyzed)), renamed)
  result <- suppressWarnings(reliability_H(
    fit = fit, cluster = meta,
    ci_method = "percentile", B = 8L, seed = 113L
  ))
  expect_identical(attr(result, "bootstrap")$n_clusters, 42L)
})
