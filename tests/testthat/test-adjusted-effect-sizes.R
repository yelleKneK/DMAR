test_that("adjusted effects match reference hypotheses and corrected totals", {
  skip_if_not_installed("car")
  frame <- expand.grid(am = factor(0:1), gear = factor(3:5), replicate = 1:7)
  frame <- frame[-c(1L, 8L, 11L, 19L), ]
  idx <- seq_len(nrow(frame))
  frame$wt <- sin(idx) + as.numeric(frame$am)
  frame$mpg <- 4 + frame$wt + as.numeric(frame$gear) +
    as.numeric(frame$am)*as.numeric(frame$gear) + cos(idx)
  fit <- lm(mpg ~ wt + am*gear, frame)
  reversed <- lm(mpg ~ gear*am + wt, frame)
  # Compare to an independent Wald construction and conventional sum coding.
  contrasts(frame$am) <- contr.sum(2L)
  contrasts(frame$gear) <- contr.sum(3L)
  coded <- lm(mpg ~ wt + am*gear, frame)
  for (type in 2:3) {
    got <- .anova_es_adjusted_table(fit, type)
    # car uses a partial argument name internally on this R version.
    oracle <- withr::with_options(
      list(warnPartialMatchArgs = FALSE),
      car::Anova(coded, type = type)
    )
    terms <- attr(terms(fit), "term.labels")
    expect_equal(got[terms, "Sum Sq"], oracle[terms, "Sum Sq"],
      tolerance =
        1e-7
    )
    a <- .anova_es_fit(fit, "eta_squared", type)
    b <- .anova_es_fit(reversed, "eta_squared", type)
    expect_equal(a$SS_total, sum((frame$mpg - mean(frame$mpg))^2))
    expect_equal(a$rows$SS_effect[a$rows$effect == "wt"],
      b$rows$SS_effect[b$rows$effect == "wt"],
      tolerance = 1e-7
    )
    for (fun in list(
      eta_squared, omega_squared, ci_eta_squared,
      ci_omega_squared
    )) {
      out <- fun(fit, estimand = "partial", ss_type = type)
      expect_identical(attr(out, "ss_type"), type)
    }
  }
  expect_error(eta_squared(
    F_value = 4, df_effect = 1, df_error = 22,
    ss_type = 3
  ), class = "dmar_refusal")
})
test_that("sample d and point-biserial r are exact inverse conversions", {
  y <- c(2, 5, 4, 6, 9, 3, 5, 8)
  g <- c(rep(1, 3), rep(0, 5))
  s <- sqrt((2*var(y[g == 1]) + 4*var(y[g == 0]))/6)
  d <- (mean(y[g == 1]) - mean(y[g == 0]))/s
  expect_equal(convert_d_r(d, 3, 5, type = "sample")$value, cor(y, g))
  expect_equal(convert_r_d(cor(y, g), 3, 5, type = "sample")$value, d)
  expect_error(convert_r_d(0.5, type = "sample"), class = "dmar_refusal")
})

test_that("the default targets equally weighted cell means across occasions", {
  f <- data.frame(
    group = factor(rep(c("a", "b", "a", "b"), c(8, 4, 3, 9))),
    time = factor(rep(c("t1", "t1", "t2", "t2"), c(8, 4, 3, 9)))
  )
  f$y <- c(
    2, 4, 3, 4, 5, 3, 2, 1, 7, 8, 9, 6, 10, 12, 11, 8, 8, 7, 9, 9, 8,
    7, 8, 7
  )
  fit <- lm(y ~ group*time, f)
  full <- lm(y ~ 0 + group:time, f)
  L <- c(-0.5, 0.5, -0.5, 0.5)
  F_ref <- drop((L %*% coef(full))^2/(L %*% vcov(full) %*% L))
  expect_equal(.anova_es_fit(fit, "eta_squared")$rows$F_value[1], F_ref)
  expect_identical(attr(eta_squared(fit), "ss_type"), 3L)
  expect_false(isTRUE(all.equal(F_ref, anova(fit)[1, "F value"])))
})

test_that(
  "generalized eta and omega variance use the selected model hypothesis",
  {
    f <- lm(iq_8 ~ treatment*factor(grade), data = pygmalion)
    table3 <- .anova_es_adjusted_table(f, 3L)
    ss <- table3[, "Sum Sq"]
    want <- ss[1L]/sum(ss)
    point <- eta_squared_generalized(f, observed = "factor(grade)")
    expect_equal(point$eta_squared_generalized[1L], want)
    check <- suppressWarnings(ci_eta_squared_generalized(f,
      observed = "factor(grade)", ci_method = "parametric"
    ))
    expect_equal(check$eta_squared_generalized, point$eta_squared_generalized)
    expect_equal(
      var_omega_squared(object = f)$omega_squared_partial[1L],
      max(0, (table3[1L, "F value"] - 1)/(table3[1L, "F value"] - 1 + nobs(f)))
    )
  }
)

test_that(
  "the generalized eta bootstrap preserves the fitted design and analysis rows",
  {
    withr::local_options(list(dmar.bootstrap_exploratory = TRUE))
    k <- 1:64
    d <- data.frame(
      y = exp(1 + sin(k/7) + cos(k)),
      g = k %% 2, x = cos(k/3), off = sin(k/5), w = 3, keep = k %% 5 != 0
    )
    d$x[c(6, 17)] <- NA_real_
    fit <- lm(log(y) ~ factor(g)*I(x - 1) + offset(off),
      data = d,
      subset = keep, weights = w, na.action = na.exclude
    )
    out <- suppressWarnings(ci_eta_squared_generalized(fit,
      ci_method = "bootstrap",
      B = 20L, seed = 22L
    ))

    # Independent, equal-level Wald hypotheses in the analyzed sample. Constant
    # estimation weights cancel in each ratio of effect and residual SS.
    included <- d$keep & !is.na(d$x)
    g <- ifelse(d$g[included] == 0, 1, -1)
    x <- d$x[included] - 1
    X <- cbind(1, g, x, g*x)
    V <- solve(crossprod(X))
    y <- log(d$y[included]) - d$off[included]
    fitted <- drop(X %*% V %*% crossprod(X, y))
    residuals <- y - fitted
    withr::local_seed(22L)
    draws <- replicate(20, {
      response <- fitted + sample(residuals, replace = TRUE)
      beta <- V %*% crossprod(X, response)
      rss <- sum((response - X %*% beta)^2)
      ss <- as.numeric(beta[-1])^2/diag(V)[-1]
      ss/(ss + rss)
    })
    want <- apply(draws, 1, quantile, probs = c(0.025, 0.975), names = FALSE)
    expect_identical(attr(out, "B_used"), 20L)
    expect_equal(out$ci_lower, as.numeric(want[1, ]), tolerance = 1e-9)
    expect_equal(out$ci_upper, as.numeric(want[2, ]), tolerance = 1e-9)

    d$w[1] <- 2
    unequal <- update(fit, data = d)
    expect_error(ci_eta_squared_generalized(unequal, ci_method = "bootstrap"),
      "equal observation weights",
      class = "dmar_refusal"
    )
  }
)
