test_that("standardized intervals give the nominal tails of the t pivot", {
  # Condition on a chi-square denominator to integrate the defining normal
  # probability directly. This oracle is independent of pt() and the root
  # finder used for the reported noncentrality limits.
  check <- function(result, observed_t, scale, df) {
    tail <- function(lambda, lower) {
      integrand <- function(v) {
        stats::pnorm(observed_t*sqrt(v/df) - lambda, lower.tail = lower)*
          stats::dchisq(v, df)
      }
      stats::integrate(integrand, 0, Inf,
        abs.tol = 1e-12,
        rel.tol = 1e-12
      )[["value"]]
    }
    limits <- read_test_field(result, "value")[match(
      c("ci_lower", "ci_upper"),
      read_test_field(result, "term")
    )]
    expect_true(all(is.finite(limits)))
    probabilities <- c(
      tail(limits[1]/scale, FALSE),
      tail(limits[2]/scale, TRUE)
    )
    # Check endpoint error on its probability scale to within one part in
    # ten million of the nominal tail.
    expect_close(probabilities, rep(0.025, 2L), rel = 1e-7)
  }
  n <- 36L
  check(ci_sm(sm = 0.5, N = n), 0.5*sqrt(n), 1/sqrt(n), n - 1L)

  n_control <- 18L
  n_experimental <- 27L
  se <- sqrt(1/n_control + 1/n_experimental)
  check(
    ci_smd_c(smd_c = 0.6, n_C = n_control, n_E = n_experimental),
    0.6/se, se, n_control - 1L
  )

  weights <- c(1, -0.4, -0.6)
  counts <- c(18L, 20L, 24L)
  se <- sqrt(sum((weights^2)/counts))
  check(ci_sc(
    ncp = 1.8, s_anova = 1, c_weights = weights, n_per_group = counts,
    N = sum(counts)
  ), 1.8, se, sum(counts) - length(counts))

  cov_means <- c(4, 6, 8)
  ss_within <- 510
  adjusted_se <- sqrt(se^2 + (sum(weights*cov_means)^2)/ss_within)
  for (standardizer in c("s_ancova", "s_anova")) {
    res <- ci_sc_ancova(
      contrast = 1.3, s_anova = 2, s_ancova = 1.5,
      standardizer = standardizer, c_weights = weights,
      n_per_group = counts, cov_means = cov_means,
      SS_within_X = ss_within
    )
    ratio <- if (standardizer == "s_anova") 1.5/2 else 1
    check(
      res, 1.3/(1.5*adjusted_se), ratio*adjusted_se,
      sum(counts) - length(counts) - 1L
    )
  }
})

test_that(
  "noncentral chi-square interval limits attain both Poisson-mixture tails",
  {
    # A noncentral chi-square with noncentrality lambda mixes central
    # chi-squares over k ~ Poisson(lambda / 2). The omitted Poisson mass is
    # below 1e-14 and the reference uses only the central chi-square CDF.
    res <- ci_nc_chisq(chisq = 58, df = 12L, conf_level = 0.95)
    for (i in 1:2) {
      lambda <- res$value[match(c("ci_lower", "ci_upper")[i], res$term)]
      k <- 0:stats::qpois(1e-14, lambda/2, lower.tail = FALSE)
      probability <- sum(
        stats::dpois(k, lambda/2)*
          stats::pchisq(58, df = 12 + 2*k, lower.tail = i == 2L)
      )
      expect_close(probability, 0.025, rel = 1e-7)
    }
  }
)

test_that(
  "simple eigenvalue interval endpoints satisfy Anderson's log-scale pivot",
  {
    covariance <- matrix(c(4, 1, 1, 2), 2L)
    n <- 51L
    # The analytic roots of the characteristic polynomial are 3 +/- sqrt(2).
    eigenvalues <- 3 + c(1, -1)*sqrt(2)
    for (k in seq_along(eigenvalues)) {
      res <- ci_eigenvalue(covariance, N = n, which_eigenvalue = k)
      limits <- res$value[match(c("ci_lower", "ci_upper"), res$term)]
      z <- log(limits/eigenvalues[k])*sqrt((n - 1L)/2)
      expect_close(stats::pnorm(z), c(0.025, 0.975), rel = 1e-12)
    }
  }
)

test_that(
  "Scheffe endpoints are the projection of the model confidence ellipsoid",
  {
    fit <- stats::lm(weight ~ group, data = datasets::PlantGrowth)
    res <- ci_scheffe(fit, contrasts = c(-1, 0.5, 0.5))
    # In the treatment-coded lm, average(treatments) - control cancels the
    # intercept and weights the two coefficient differences equally.
    contrast <- c(0, 0.5, 0.5)
    center <- sum(contrast*stats::coef(fit))
    variance <- drop(crossprod(contrast, stats::vcov(fit) %*% contrast))
    rank <- 2L
    radius <- sqrt(rank*stats::qf(0.95, rank, stats::df.residual(fit))*variance)
    expect_close(c(res$ci_lower, res$ci_upper), center + c(-radius, radius),
      rel = 1e-12
    )
  }
)

test_that(
  base::paste0(
    "signal-to-noise and squared distance limits invert the noncentral F ",
    "on their own scales"
  ),
  {
    # Condition on the Poisson count in a noncentral chi-square numerator.
    # The transformed F is then central beta, including in the upper tail.
    check <- function(
      bounds, statistic, df1, df2, multiplier) {
      x <- statistic*df1/(df2 + statistic*df1)
      for (i in seq_along(bounds)) {
        lambda <- multiplier*bounds[[i]]
        stopifnot(is.finite(lambda), lambda > 0)
        k <- 0:stats::qpois(1e-15, lambda/2, lower.tail = FALSE)
        tail <- sum(stats::dpois(k, lambda/2)*
                      stats::pbeta(x, df1/2 + k, df2/2, lower.tail = i == 2L))
        expect_close(tail, 0.025, rel = 1e-6)
      }
    }
    snr <- ci_snr(F_value = 6, df_1 = 4L, df_2 = 60L, N = 70L)
    check(
      snr$value[match(c("ci_lower", "ci_upper"), snr$term)], 6, 4L,
      60L, 70L
    )

    pvaf <- ci_pvaf(F_value = 6, df_1 = 4L, df_2 = 60L, N = 70L)
    limits <- pvaf$value[match(c("ci_lower", "ci_upper"), pvaf$term)]
    check(limits/(1 - limits), 6, 4L, 60L, 70L)

    distance <- 0.9
    p <- 2L
    n1 <- 40L
    n2 <- 55L
    one <- ci_mahalanobis(D2 = distance, n_1 = n1, p = p)
    df2 <- n1 - p
    statistic <- n1*distance*df2/(p*(n1 - 1L))
    check(c(one$ci_lower, one$ci_upper), statistic, p, df2, n1)
    two <- ci_mahalanobis(D2 = distance, n_1 = n1, n_2 = n2, p = p)
    multiplier <- n1*n2/(n1 + n2)
    df2 <- n1 + n2 - p - 1L
    statistic <- multiplier*distance*df2/(p*(n1 + n2 - 2L))
    check(c(two$ci_lower, two$ci_upper), statistic, p, df2, multiplier)
  }
)

test_that(
  base::paste0(
    "generalized eta squared bootstrap endpoints equal empirical ",
    "variance-fraction quantiles"
  ),
  {
    group <- datasets::PlantGrowth$group
    y <- datasets::PlantGrowth$weight
    expect_warning(
      result <- ci_eta_squared_generalized(stats::aov(y ~ group),
        ci_method = "bootstrap",
        B = 1000L, seed = 113L
      ),
      "Coverage has not been broadly validated",
      class = "dmar_result_qualified"
    )
    fitted <- stats::ave(y, group)
    residual <- y - fitted
    reference <- withr::with_seed(113L, replicate(1000L, {
      response <- fitted + sample(residual, replace = TRUE)
      center <- mean(response)
      between <- sum((stats::ave(response, group) - center)^2)
      between/sum((response - center)^2)
    }))
    limits <- stats::quantile(reference, c(0.025, 0.975), names = FALSE)
    expect_close(c(result$ci_lower, result$ci_upper), limits, rel = 1e-10)
  }
)
