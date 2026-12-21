test_that("ordinal ULS fit matches published computation for ordered items", {
  skip_if_not_installed("lavaan")
  model <- "a =~ x1+x2+x3; b =~ x4+x5+x6; c =~ x7+x8+x9"
  refs <- list(c(0.06275795, 0, 0.09874220),
               c(0.07561869, 0.04022864, 0.09908597))
  for (i in 1:2) {
    k <- c(2L, 5L)[i]
    d <- lavaan::HolzingerSwineford1939[paste0("x", 1:9)]
    d[] <- lapply(d, function(x) {
      bounds <- stats::quantile(x, seq_len(k - 1)/k)
      ordered(cut(x, c(-Inf, bounds, Inf)))
    })
    fit <- lavaan::cfa(model, d, ordered = names(d), estimator = "ULS",
                       std.lv = TRUE)
    x <- sem_fit_ordinal(fit)
    expect_equal(c(x$estimate, x$ci_lower, x$ci_upper), refs[[i]],
                 tolerance = 1e-6)
    r <- attr(x, "residuals")
    expect_equal(nrow(r), 36)
    expect_true(all(r$se >= 0 & r$p_adjusted >= r$p_value, na.rm = TRUE))
    im <- lavaan::lavInspect(fit, "wls.est")
    ob <- lavaan::lavInspect(fit, "wls.obs")
    expect_equal(r$estimate, unname(ob[r$term] - im[r$term]))
    expect_equal(x$raw_discrepancy, sum((ob - im)^2))
  }
  wrong <- lavaan::cfa(model, d, ordered = names(d), estimator = "DWLS")
  expect_error(sem_fit_ordinal(wrong), "single-group ULS")
})
