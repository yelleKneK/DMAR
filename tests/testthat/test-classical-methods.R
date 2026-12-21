test_that("lambda six agrees with distinct item-level OLS regressions", {
  raw <- USArrests
  errs <- vapply(seq_along(raw), function(i) {
    sum(residuals(lm(raw[[i]] ~ ., data = raw[-i]))^2)/(nrow(raw) - 1)
  }, numeric(1))
  expected <- 1 - sum(errs)/var(rowSums(raw))
  point <- reliability_lambda6(raw, ci_method = "none")
  expect_equal(point$estimate, expected)
  expect_equal(
    reliability_lambda6(S = cov(raw), N = nrow(raw))$estimate,
    expected
  )
  raw[3, 2] <- NA_real_
  a <- reliability_lambda6(raw, ci_method = "none")
  expect_equal(a$N, 49)
  expect_identical(attr(a, "rows_used"), setdiff(seq_len(50), 3L))
  R <- matrix(0.5, 4L, 4L) + diag(0.5, 4L)
  expect_equal(reliability_lambda6(S = R, N = 100)$estimate, 0.75)
  expect_error(reliability_lambda6(S = matrix(1, 3, 3), N = 20), "nonsingular")
  expect_error(reliability_lambda6(S = R, N = 20, ci_method = "bca"), "raw")
  expect_error(reliability_lambda6(S = R, N = 2.4), "whole")
  expect_error(reliability_lambda6(transform(raw, Assault = Inf)), "finite")
})

test_that(
  "the split is fixed and each coefficient matches independently summed scores",
  {
    raw <- USArrests
    halves <- list(c("Assault", "Rape"), c("Murder", "UrbanPop"))
    a <- rowSums(raw[halves[[1]]])
    b <- rowSums(raw[halves[[2]]])
    guttman <- 1 - var(a - b)/var(a + b)
    sb <- 2*cor(a, b)/(1 + cor(a, b))
    expect_equal(
      reliability_split_half(raw, halves, ci_method = "none")$estimate,
      guttman
    )
    expect_equal(reliability_split_half(raw, halves,
                   method = "spearman_brown",
                   ci_method = "none"
                 )$estimate, sb)
    V <- cov(raw)
    named <- reliability_split_half(
      S = V[4:1, c(2, 1, 3, 4)], N = 50,
      halves = halves
    )
    expect_equal(named$estimate, guttman)
    expect_equal(attr(named, "halves"), halves)
    raw$extraneous <- NA
    expect_equal(reliability_split_half(raw, rev(halves),
                   ci_method = "none"
                 )$estimate, guttman)
    expect_error(
      reliability_split_half(raw, list("Assault", "Assault")),
      "distinct"
    )
    expect_error(reliability_split_half(raw, list("Assault", c(
      "Murder",
      "Rape"
    )),
    method = "spearman_brown"
    ), "equal-length")
  }
)

test_that("raw reliability intervals reproduce independent paired resampling", {
  skip_if_not_installed("boot")
  d <- USArrests
  halves <- list(names(d)[1:2], names(d)[3:4])
  a <- rowSums(d[halves[[1]]])
  b <- rowSums(d[halves[[2]]])
  withr::local_seed(77)
  reference <- boot::boot(seq_len(nrow(d)), function(data, ix) {
    c(
      1 - sum(vapply(seq_along(d), function(i) {
        sum(residuals(lm(d[[i]][ix] ~ ., data = d[ix, -i, drop = FALSE]))^2)
      }, numeric(1)))/sum((rowSums(d[ix, ]) - mean(rowSums(d[ix, ])))^2),
      1 - var(a[ix] - b[ix])/var(a[ix] + b[ix])
    )
  }, R = 400L)
  from_boot <- function(index) {
    as.numeric(boot::boot.ci(reference, type = "perc", index = index)$percent[
      4:5
    ])
  }
  lambda <- reliability_lambda6(d, B = 400L, seed = 77)
  halves_out <- reliability_split_half(d, halves, B = 400L, seed = 77)
  expect_equal(c(lambda$ci_lower, lambda$ci_upper), from_boot(1))
  expect_equal(c(halves_out$ci_lower, halves_out$ci_upper), from_boot(2))
  expect_equal(attr(lambda, "bootstrap")$B_used, 400)
  expect_error(
    reliability_split_half(d, halves,
      B = 400L, seed = 77,
      progress = function(done, total) done < 7L
    ),
    class = "dmar_bootstrap_cancelled"
  )
  expect_equal(
    reliability_split_half(d, halves, B = 400L, seed = 77),
    halves_out
  )
})

test_that("median and mean centers give manual sums-of-squares ratios", {
  d <- PlantGrowth
  for (how in c("median", "mean")) {
    res <- levene_test(weight ~ group, data = d, center = how)
    groups <- split(d$weight, d$group)
    z <- lapply(groups, function(y) abs(y - match.fun(how)(y)))
    means <- vapply(z, mean, numeric(1))
    within <- sum(vapply(z, function(v) sum((v - mean(v))^2), numeric(1)))
    F_value <- sum(lengths(z)*(means - mean(unlist(z)))^2)/2/(within/27)
    expect_equal(res$statistic, F_value)
    expect_equal(res$p_value, pf(F_value, 2, 27, lower.tail = FALSE))
    if (requireNamespace("car", quietly = TRUE)) {
      ref <- car::leveneTest(weight ~ group, d, center = match.fun(how))
      expect_equal(res$statistic, ref[["F value"]][1])
    }
  }
  d$weight[1] <- NA_real_
  for (fn in list(levene_test, obrien_test)) {
    expect_equal(fn(d$weight, d$group)$N, nrow(d) - 1)
    expect_error(fn(d$weight, d$group, na_action = stats::na.fail), "missing")
    expect_error(
      fn(weight ~ group + as.numeric(group), data = d),
      "one grouping"
    )
    expect_error(fn(weight ~ group, data = d, group = d$group), "one two-sided")
  }
  expect_warning(lim <- levene_test(c(-1, 1, -2, 2), c(1, 1, 2, 2)),
    class = "dmar_error_variance_zero"
  )
  expect_equal(lim$statistic, Inf)
  expect_warning(zero <- levene_test(rep(c(-1, 1), 2), c(1, 1, 2, 2)),
    class = "dmar_error_variance_zero"
  )
  expect_true(is.na(zero$p_value))
})

test_that(
  base::paste0(
    "delta method aligns coefficients, handles smooth functions and marks ",
    "irregular inference"
  ),
  {
    fit <- lm(mpg ~ wt + hp, data = mtcars)
    b <- coef(fit)
    V <- vcov(fit)
    d <- c("(Intercept)" = 0, wt = 1/b[["hp"]], hp = -b[["wt"]]/b[["hp"]]^2)
    g <- function(b) b[["wt"]]/b[["hp"]]
    ref <- sqrt(drop(d %*% V %*% d))
    res <- delta_method(fit, g)
    expect_equal(res$se, ref)
    expect_equal(res$ci_lower, g(b) - qnorm(0.975)*ref)
    expect_equal(attr(res, "gradient"), d, tolerance = 1e-8)
    expect_equal(
      delta_method(b, g, V[3:1, c(2, 1, 3)], gradient = rev(d))$se,
      ref
    )
    expect_equal(delta_method(b, g, V, gradient = function(b) d)$se, ref)
    if (requireNamespace("car", quietly = TRUE)) {
      expect_equal(res$se, car::deltaMethod(fit, "wt / hp")$SE)
    }
    V2 <- diag(2)
    dimnames(V2) <- list(c("x", "y"), c("x", "y"))
    b2 <- c(x = 0, y = 2)
    expect_error(
      delta_method(b2, function(x) abs(x[[1]]), V2),
      "derivatives disagree"
    )
    expect_warning(stationary <- delta_method(b2, function(x) x[[1]]^2, V2),
      class = "dmar_zero_delta_variance"
    )
    expect_equal(stationary$se, 0)
    expect_true(is.na(stationary$ci_lower))
    expect_error(delta_method(b2, function(x) 1, unname(V2)), "Name the rows")
    expect_error(
      delta_method(b2, function(x) 1, V2, gradient = c(x = 1, z = 2)),
      "derivative"
    )
    V2[1, 2] <- V2[2, 1] <- 2
    expect_error(delta_method(b2, function(x) 1, V2), "semidefinite")
  }
)

test_that("variance tests preserve F across extreme changes in units", {
  for (fn in list(levene_test, obrien_test)) {
    f <- fn(PlantGrowth$weight, PlantGrowth$group)$statistic
    for (mult in c(1e-150, 1e155)) {
      expect_equal(fn(PlantGrowth$weight*mult, PlantGrowth$group)$statistic, f)
    }
  }
})

test_that("named roots and redundancies match known orthogonal populations", {
  S <- diag(5)
  labels <- c("x1", "x2", "x3", "y1", "y2")
  dimnames(S) <- list(labels, labels)
  S[1, 4] <- S[4, 1] <- 0.8
  S[2, 5] <- S[5, 2] <- -0.4
  xx <- labels[1:3]
  yy <- labels[4:5]
  a <- canonical_correlation(x = xx, y = yy, S = S, N = 150)
  b <- set_correlation(x = xx, y = yy, S = S, N = 150)
  expect_equal(a$correlation, c(0.8, 0.4))
  expect_equal(a$df, c(6, 2))
  expect_equal(a$redundancy_y_given_x, c(0.64, 0.16)/2)
  expect_equal(b$redundancy_x_given_y, (0.64 + 0.16)/3)
  expect_equal(b$set_R2, 1 - (1 - 0.64)*(1 - 0.16))
  expect_equal(b$wilks_lambda, det(S)/(det(S[xx, xx])*det(S[yy, yy])))
  expect_equal(b$chi_square, -146*log(det(S)))
  expect_equal(a$chi_square[2], -146*log(1 - 0.16))
  weights <- attr(a, "weights")
  expect_equal(unname(t(weights$x) %*% S[xx, yy] %*% weights$y), diag(c(
    0.8,
    0.4
  )))
  expect_equal(unname(t(weights$x) %*% weights$x), diag(2))
})

test_that(
  base::paste0(
    "canonical analysis matches independent QR and residualization for ",
    "each adjustment"
  ),
  {
    d <- mtcars
    d$hp[3] <- NA
    xx <- c("mpg", "disp", "drat")
    yy <- c("hp", "wt")
    z <- c("am", "qsec")
    d0 <- d[-3, ]
    A <- as.matrix(d0[xx])
    B <- as.matrix(d0[yy])
    Z <- cbind(1, as.matrix(d0[z]))
    for (how in c("both", "x", "y")) {
      X <- if (how %in% c("both", "x")) lm.fit(Z, A)$residuals else A
      Y <- if (how %in% c("both", "y")) lm.fit(Z, B)$residuals else B
      expected <- cancor(X, Y)$cor
      fit <- canonical_correlation(d, xx, yy, covariates = z, adjust = how)
      expect_equal(fit$correlation, expected)
      expect_equal(attr(fit, "rows_used"), setdiff(seq_len(32), 3L))
      weights <- attr(fit, "weights")
      scores_x <- scale(X) %*% weights$x
      scores_y <- scale(Y) %*% weights$y
      expect_equal(unname(cor(scores_x, scores_y)), diag(expected))
      expect_equal(cor(X, scores_x), attr(fit, "loadings")$x)
      out <- set_correlation(d, xx, yy, z, how)
      ref <- 1 - det(cov(lm.fit(cbind(1, X), Y)$residuals))/det(cov(Y))
      expect_equal(out$set_R2, ref)
      rs <- colSums(lm.fit(cbind(1, X), Y)$residuals^2)
      expect_equal(out$redundancy_y_given_x, mean(1 - rs/colSums(scale(Y,
                                                                   scale = FALSE
                                                                 )^2)))
      from_S <- set_correlation(
        x = xx, y = yy, covariates = z,
        adjust = how, S = cov(d0), N = nrow(d0)
      )
      expect_equal(from_S$set_R2, ref)
      if (how != "both") {
        expect_true(is.na(out$p_value))
        expect_equal(out$test_status, "descriptive_semipartial")
      }
    }
    reg <- lm(mpg ~ drat + disp, d)
    expect_equal(
      set_correlation(d, "mpg", c("drat", "disp"))$set_R2,
      summary(reg)$r.squared
    )
    expect_error(canonical_correlation(d, xx, c("wt", "mpg")), "distinct")
    expect_error(
      canonical_correlation(d, xx, "wt", adjust = "x"),
      "requires covariates"
    )
    expect_error(canonical_correlation(d[1:5, ], xx, yy), "More complete")
    d$copy <- d$mpg
    expect_error(
      canonical_correlation(d, c("mpg", "copy"), "hp"),
      "independent"
    )
    perfect <- canonical_correlation(d, "mpg", "copy")
    expect_match(perfect$test_status, "perfect_root")
    expect_equal(perfect$correlation, 1)
    expect_true(is.na(perfect$p_value))
  }
)
