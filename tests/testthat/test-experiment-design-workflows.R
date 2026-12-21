test_that("external error reproduces full-model simple tests", {
  set.seed(510)
  d <- expand.grid(g = factor(1:2), h = factor(1:3), s = factor(1:2), i = 1:6)
  d$y <- rnorm(nrow(d), as.numeric(d$g)*as.numeric(d$h) + as.numeric(d$s))
  full <- lm(y ~ g*h*s, d)
  fit <- lm(y ~ g*h, d[d$s == 1, ])
  base <- suppressWarnings(simple_effects_AB(fit))
  mse <- deviance(full)/df.residual(full)
  ref <- suppressWarnings(simple_effects_AB(fit, error_ms = mse, error_df = 60))
  expect_equal(ref$df_error, rep(60, 5))
  expect_equal(base$df_error, rep(30, 5))
  expect_equal(ref$F_value, base$F_value*deviance(fit)/df.residual(fit)/mse)
  expect_equal(ref$p_value, pf(ref$F_value, ref$df_effect, 60,
    lower.tail = FALSE
  ))
  expect_error(simple_effects_AB(fit, error_ms = mse),
    class = "dmar_argument_invalid"
  )
  expect_error(
    simple_effects_AB(fit,
      error_term = "welch",
      error_ms = mse, error_df = 60
    ),
    class = "dmar_argument_invalid"
  )
})

test_that("weighted grid and row/joint tests use the same coefficient map", {
  set.seed(991)
  d <- expand.grid(
    g = factor(letters[1:3]), s = factor(c("L", "H")),
    batch = factor(1:2), i = 1:8
  )
  d$x <- rnorm(nrow(d))
  d$y <- rnorm(nrow(d), as.numeric(d$g)*as.numeric(d$s) + 0.5*d$x)
  fit <- lm(y ~ g*s + batch + x, d)
  w <- expand.grid(s = levels(d$s), batch = levels(d$batch))
  w$proportion <- c(0.1, 0.2, 0.4, 0.3)
  ans <- adjusted_means(fit, by = "g", target_proportions = w)
  L <- t(vapply(levels(d$g), function(g) {
    grid <- transform(w, g = g, x = mean(d$x))
    colSums(model.matrix(delete.response(terms(fit)), grid, xlev = fit$xlevels)*
              w$proportion)
  }, numeric(length(coef(fit)))))
  expect_equal(ans$estimate, unname(drop(L %*% coef(fit))))
  expect_equal(ans$se, unname(sqrt(diag(L %*% vcov(fit) %*% t(L)))))
  expect_error(adjusted_means(fit, by = "g", target_proportions = w[-1, ]),
    class = "dmar_argument_invalid"
  )
  C <- rbind(A_B = c(1, -1, 0), B_C = c(0, 1, -1))
  family <- contrast_family(fit, C,
    by = "g", target_proportions = w,
    adjust = "holm"
  )
  K <- C %*% L
  psi <- drop(K %*% coef(fit))
  S <- K %*% vcov(fit) %*% t(K)
  expect_equal(family$estimate[1:2], unname(psi))
  expect_equal(attr(family, "contrast_covariance"), S)
  expect_equal(family$statistic[3], drop(crossprod(psi, solve(S, psi)))/2)
  expect_equal(family$p_adjusted[1:2], p.adjust(family$p_value[1:2], "holm"))
  coef_test <- contrast_family(fit, K, basis = "coefficients", adjust = "holm")
  expect_equal(family$statistic, coef_test$statistic)
  scaled <- contrast_family(fit, K*c(1e-10, 1e9), basis = "coefficients")
  expect_equal(scaled$statistic, family$statistic)
  redundant <- rbind(K, sum = colSums(K))
  expect_equal(
    contrast_family(fit, redundant, basis = "coefficients")$df_1[4],
    2
  )
  conflicting <- contrast_family(fit, redundant,
    null = c(0, 0, 1),
    basis = "coefficients"
  )
  expect_equal(conflicting$status[4], "incompatible_or_zero_variance")
  # Removing a cell leaves the other cell differences estimable.
  sparse <- lm(y ~ g*s, d[!(d$g == "c" & d$s == "L"), ])
  z <- contrast_family(sparse, rbind(
    first = c(1, -1, 0, 0, 0, 0),
    last = c(0, 0, -1, 0, 0, 1)
  ))
  expect_equal(z$status, c("estimable", "not_estimable", "not_estimable"))
})

test_that(
  "ANCOVA records target factors and an unidentified slope diagnostic",
  {
    set.seed(1202)
    d <- expand.grid(
      g = factor(letters[1:2]), category = factor(c("x", "y")),
      rep = 1:8
    )
    d$z <- rnorm(nrow(d))
    d$z[d$g == "a"] <- 2
    d$y <- rnorm(nrow(d), as.numeric(d$g) + 2*d$z + as.numeric(d$category))
    w <- data.frame(category = levels(d$category), proportion = c(0.8, 0.2))
    a <- suppressWarnings(ancova(d, "y", "g", "z",
      categorical_covariates = "category",
      target_proportions = w, retain_fit = TRUE
    ))
    fit <- lm(y ~ g + z + category, d)
    ref <- adjusted_means(fit, by = "g", target_proportions = w)
    expect_equal(a$value[startsWith(a$term, "adjusted_mean[")], ref$estimate)
    expect_equal(attr(a, "slope_diagnostic"), "not_estimable")
    expect_true(all(is.na(a$value[grepl("homogeneity", a$term)])))
    expect_true(is.finite(a$value[a$term == "F_value"]))
    b <- suppressWarnings(ancova(d, "y", "g",
      categorical_covariates = "category"
    ))
    expect_equal(attr(b, "slope_diagnostic"), "not_applicable")
    expect_error(dmar_emmeans(b, ~g), class = "dmar_argument_invalid")
    if (requireNamespace("emmeans", quietly = TRUE)) {
      e <- as.data.frame(dmar_emmeans(a, ~g, weights = w$proportion))
      expect_equal(e$emmean, ref$estimate)
      expect_equal(e$SE, ref$se)
    }
  }
)

test_that(
  "one-margin analyses and each stacked margin reproduce scalar tests",
  {
    designs <- list(
      list(
        f = equivalence_c, extra = list(
          contrast = 0.1, se = 0.1,
          df_error = 40
        ),
        prefix = "contrast"
      ),
      list(
        f = equivalence_smd, extra = list(
          smd = 0.1, n_1 = 40,
          n_2 = 40
        ),
        prefix = "smd"
      ),
      list(
        f = equivalence_r, extra = list(r = 0.1, N = 40),
        prefix = "cor"
      )
    )
    for (s in designs) {
      margin <- data.frame(
        margin_id = c("both", "lower"),
        lower = c(0.4, 0.4), upper = c(0.3, NA_real_)
      )
      names(margin)[2:3] <- paste0(s$prefix, c("_lower", "_upper"))
      a <- do.call(equivalence_margins, c(list(s$f, margin), s$extra))
      ref <- do.call(s$f, c(s$extra, as.list(margin[1, 2:3])))
      one <- do.call(s$f, c(s$extra, as.list(margin[2, 2, drop = FALSE])))
      expect_equal(a$value[a$margin_id == "both"], ref$value)
      expect_equal(a$value[a$margin_id == "lower"], one$value)
      expect_equal(
        one$value[one$term == "p_noninferiority"],
        ref$value[ref$term == "p_lower"]
      )
      expect_true(all(is.na(one$value[one$term %in% c(
        "p_tost", "p_upper",
        "equivalent"
      )])))
      expect_equal(attr(one, "p_sentence"), "p_noninferiority")
      if (s$prefix == "contrast" && requireNamespace("ggplot2",
            quietly = TRUE
          )) {
        fig <- plot_equivalence(one)
        expect_equal(as.character(fig$data$verdict), attr(one, "verdict"))
      }
    }
  }
)
