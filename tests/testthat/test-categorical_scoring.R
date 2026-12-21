# Independent conditional expectation and bivariate rectangle integrals for
# the variance of the keyed true score and of the observed composite.
.keyed_oracle <- function(parts, keys, weights, basis) {
  k <- length(keys)
  t <- parts$thresh
  lambda <- parts$loadings
  wt <- unname(weights)
  conditional <- function(z) {
    total <- numeric(length(z))
    for (i in seq_len(k)) {
      p <- vapply(c(-Inf, t[[i]], Inf), function(cut) {
        stats::pnorm((cut - lambda[i]*z)/sqrt(1 - lambda[i]^2))
      }, numeric(length(z)))
      p <- matrix(p, nrow = length(z))
      total <- total + wt[i]*drop((p[, -1, drop = FALSE] - p[, -ncol(p),
                                     drop = FALSE
                                   ]) %*% keys[[i]])
    }
    total
  }
  E <- function(fn) {
    stats::integrate(function(z) fn(z)*stats::dnorm(z), -9, 9,
      rel.tol = 1e-9
    )$value
  }
  mean_score <- E(conditional)
  v_true <- E(function(z) conditional(z)^2) - mean_score^2
  second <- 0
  for (i in seq_len(k)) {
    ti <- c(-Inf, t[[i]], Inf)
    second <- second + wt[i]^2*sum(diff(stats::pnorm(ti))*keys[[i]]^2)
    if (i < k) for (j in seq.int(i + 1L, k)) {
      tj <- c(-Inf, t[[j]], Inf)
      R <- matrix(c(1, basis[i, j], basis[i, j], 1), 2, 2)
      for (a in seq_along(keys[[i]])) for (b in seq_along(keys[[j]])) {
        p <- as.numeric(mvtnorm::pmvnorm(c(ti[a], tj[b]), c(
          ti[a + 1],
          tj[b + 1]
        ),
        corr = R
        ))
        second <- second + 2*wt[i]*wt[j]*keys[[i]][a]*keys[[j]][b]*p
      }
    }
  }
  v_true/(second - mean_score^2)
}

test_that(
  "category scores and weights reproduce independent composite integrals",
  {
    skip_if_not_installed("lavaan")
    skip_if_not_installed("mvtnorm")
    z <- as.data.frame(lapply(
      lavaan::HolzingerSwineford1939[paste0("x", 1:5)],
      function(x) {
        as.integer(cut(x, stats::quantile(x, c(0, 0.3, 0.65, 1)),
          include.lowest = TRUE
        ))
      }
    ))
    keys <- list(x1 = c("3" = -4, "1" = 3, "2" = 1), x3 = c(
      "1" = 0,
      "2" = 1, "3" = 5
    ))
    w <- c(x3 = 0.5, x2 = -0.35, x1 = -1.1, x5 = 0.7, x4 = 1)
    parts <- .omega_c_parts(z)
    for (denom in c("observed", "model_implied")) {
      ans <- reliability_omega_categorical(z,
        keys = keys, weights = w,
        denominator = denom
      )
      scoring <- attr(ans, "scoring")
      target <- .keyed_oracle(
        parts, scoring$keys, scoring$weights,
        if (denom == "observed") parts$rho_sat else parts$rho_model
      )
      expect_equal(ans$value[ans$term == "estimate"], unname(target),
        tolerance = 1e-7
      )
      expect_identical(names(scoring$weights), names(z))
    }
    wrapped <- reliability(z,
      type = "omega_categorical", keys = keys,
      weights = w
    )
    direct <- reliability_omega_categorical(z, keys = keys, weights = w)
    expect_identical(wrapped$value, direct$value)
    expect_error(reliability_omega_categorical(z, weights = rep(0, 5)),
      class = "dmar_argument_invalid"
    )
    expect_error(reliability_omega_categorical(z, keys = list(x3 = c("1" = 3))),
      class = "dmar_argument_invalid"
    )
    expect_error(reliability(z, type = "alpha", keys = keys),
      class = "dmar_argument_invalid"
    )
  }
)

test_that("keyed scoring stays fixed through resampling and imputation", {
  skip_if_not_installed("lavaan")
  skip_if_not_installed("mice")
  local_small_B()
  z <- as.data.frame(lapply(
    lavaan::HolzingerSwineford1939[paste0("x", 1:5)],
    function(x) {
      as.integer(cut(x, stats::quantile(x, c(0, 0.3, 0.65, 1)),
        include.lowest = TRUE
      ))
    }
  ))
  keys <- list(x1 = c("1" = 7, "2" = 1, "3" = -3), x4 = c(
    "1" = -1, "2" = 2,
    "3" = 3
  ))
  w <- c(-1, 2, 1, 0.25, 1.5)
  score <- .omega_c_scoring(z, keys, w)
  # If an intermediate category drops out, the surviving responses
  # still have original scores 7 and -3 (a ten-point contrast).
  sub <- z[z$x1 != 2, ]
  target <- reliability_omega_categorical(sub, keys = keys, weights = w)
  expect_equal(
    .omega_c_point_fn("observed", score)(sub),
    target$value[target$term == "estimate"]
  )
  b <- suppressWarnings(reliability_omega_categorical(z,
    keys = keys, weights = w,
    ci_method = "percentile", B = 10L, seed = 17
  ))
  expect_identical(attr(b, "bootstrap")$attempted, 10L)
  expect_true(is.finite(b$value[b$term == "se"]))
  z$x1[seq(3, nrow(z), 11)] <- NA
  local_mocked_bindings(
    .mi_imputations_floor = function(m) as.integer(m),
    .mi_imputations_rule = function(...) NA_integer_,
    .package = "DMAR"
  )
  # Regenerate the exact completed sets under the same seed and fit each
  # with the public complete-data entry point.
  set.seed(31)
  imputed <- .mi_complete(z, names(z), "pmm", 3L, .MI_MAXIT)$data
  replay <- vapply(imputed, function(d) {
    fit <- reliability_omega_categorical(d, keys = keys, weights = w)
    fit$value[fit$term == "estimate"]
  }, numeric(1))
  a <- suppressWarnings(reliability_omega_categorical(z,
    ci_method = "percentile",
    missing = "mi",
    keys = keys, weights = w, imputations = 3L, B = 8L, seed = 31
  ))
  expect_equal(a$value[a$term == "estimate"], mean(replay))
  expect_equal(attr(a, "bootstrap")$attempted, 8L)
  expect_identical(attr(a, "scoring"), score)
})

test_that("a nonpositive keyed score variance cannot produce reliability", {
  theta <- rep(list(0), 3L)
  den <- matrix(-0.9, 3L, 3L)
  diag(den) <- 1
  expect_true(is.na(.gy_omega_from_components(theta, matrix(0.4, 3, 3), den,
                weights = c(1, 1, 1), increments = list(1, 1, 1)
              )))
})
