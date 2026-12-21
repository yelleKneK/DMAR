test_that("Lin concordance has a finite interval for zero sample covariance", {
  # At zero sample covariance the ratio-of-variances representation is finite.
  orthogonal <- lin_ccc(rep(c(-1, 1), 2), rep(c(-1, 1), each = 2))
  expect_true(all(is.finite(orthogonal$value)))
})

test_that(
  "prior, likelihood and posterior are on the fitted standardized scale",
  {
    skip_if_not_installed("ggplot2")
    fit <- bayes_one_sample_t(
      x = c(0, 0.5, 1.2, 2.1, 3, 3.2, 2.8),
      prior_mean = 0.3, prior_sd = 0.5
    )
    p <- plot_bayes_t(fit, xlim = c(-2, 4))
    d <- p$data
    groups <- split(d, d$curve)
    vals <- setNames(fit$value, fit$term)
    expect_equal(groups$Prior$density, dnorm(groups$Prior$delta, 0.3, 0.5))
    q <- groups$Likelihood$delta
    index <- round(seq(1, length(q), length.out = 7))
    df <- unname(vals["df"])
    n <- unname(vals["N"])
    # Independent integration over the central chi-square mixture.
    reference <- vapply(q[index], function(delta) {
      integrate(function(v) {
        u <- sqrt(v/df)
        u*dnorm(vals["t_value"]*u - delta*sqrt(n))*dchisq(v, df)
      }, 0, Inf, rel.tol = 1e-9)$value*sqrt(n)/.chi_mean_factor(df)
    }, numeric(1))
    expect_equal(groups$Likelihood$density[index], reference, tolerance = 1e-7)
    post <- attr(fit, "posterior")
    expect_equal(groups$Posterior$density, approx(post$delta, post$density,
                   xout = groups$Posterior$delta, yleft = 0, yright = 0
                 )$y)
  }
)

test_that("ROC interpretation reports counts for a designated event group", {
  x <- c(1, 3, 4)
  y <- c(1, 1, 2, 3, 5)
  expect_warning(out <- vargha_delaney_A(x, y, roc = TRUE),
    class = "dmar_result_qualified"
  )
  d <- outer(x, y, "-")
  expect_equal(attr(out, "roc_counts"), c(
    n_event = 3, n_nonevent = 5,
    concordant_pairs = sum(d > 0), discordant_pairs = sum(d < 0),
    tied_pairs = sum(
      d == 0
    )
  ))
})
