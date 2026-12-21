test_that("ci_c_ancova returns the per-comparison t interval by default", {
  # Maxwell, Delaney, and Kelley (2027) example: three groups, ten per group.
  # SS_within_X = 752.5 is the within-groups sum of squares of the pretest
  # covariate, recomputed exactly from the chapter data (shipped as
  # depression_bdi): sum by group of (bdi_pre - group mean)^2. The value 313.37
  # is the within-groups SS the covariate explains in the posttest,
  # SS_within(Post) - SS_error(ANCOVA) = 313.365, a different row of the
  # decomposition.
  out <- ci_c_ancova(
    adj_means = c(7.5, 12, 14), s_ancova = sqrt(29),
    c_weights = c(1, -1, 0), n_per_group = 10,
    cov_means = c(17, 17.7, 17.4), SS_within_X = 752.5
  )
  expect_s3_class(out, "data.frame")
  expect_equal(out$term, c("ci_lower", "contrast", "ci_upper"))
  # Point estimate is the contrast of adjusted means.
  expect_equal(out$value[out$term == "contrast"], 7.5 - 12)
  # Interval is symmetric about the point estimate (t-based, single contrast).
  psi <- out$value[out$term == "contrast"]
  expect_equal(
    out$value[out$term == "ci_lower"] - psi,
    -(out$value[out$term == "ci_upper"] - psi)
  )
  # Anchor the limits so the constant cannot drift again.
  expect_equal(out$value[out$term == "ci_lower"], -9.458423, tolerance = 1e-6)
  expect_equal(out$value[out$term == "ci_upper"], 0.458423, tolerance = 1e-6)
})

test_that(
  "the chapter example's SS_within_X reproduces from the chapter data",
  {
    # The authoritative source for the 752.5 in the example above: the
    # book's own data, shipped as depression_bdi.
    data("depression_bdi", package = "DMAR", envir = environment())
    d <- depression_bdi
    SS_within_X <- sum(tapply(
      d$bdi_pre, d$condition,
      function(x) sum((x - mean(x))^2)
    ))
    expect_equal(SS_within_X, 752.5)
    # And the fingerprint quantities the example quotes.
    fit <- lm(bdi_post ~ bdi_pre + condition, data = d)
    expect_equal(sum(residuals(fit)^2)/fit$df.residual, 29, tolerance = 5e-3)
    expect_equal(
      as.vector(tapply(d$bdi_pre, d$condition, mean)),
      c(17, 17.7, 17.4)
    )
  }
)

test_that("procedure = 'bryant_paulson' forwards to ci_c_ancova_bp", {
  # two Bryant-Paulson root finds; the t interval anchor above runs on CRAN
  skip_on_cran()
  adj <- c(7.5, 12, 14)
  s <- sqrt(29)

  via_ci_c_ancova <- ci_c_ancova(
    adj_means = adj, s_ancova = s, n_per_group = 10,
    procedure = "bryant_paulson"
  )
  direct <- ci_c_ancova_bp(adj_means = adj, s_ancova = s, n_per_group = 10)

  expect_equal(via_ci_c_ancova, direct)
  expect_identical(
    attr(via_ci_c_ancova, "critical_value"),
    attr(direct, "critical_value")
  )
})

test_that(
  "procedure = 'bryant_paulson' forwards c_weights and extra arguments",
  {
    # two Bryant-Paulson root finds; the t interval anchor above runs on CRAN
    skip_on_cran()
    adj <- c(3.595, 3.619, 4.102, 4.515, 4.618, 4.876)
    s <- sqrt(0.01326)
    cw <- c(0.5, 0.5, -0.25, -0.25, -0.25, -0.25)

    via_ci_c_ancova <- ci_c_ancova(
      adj_means = adj, s_ancova = s, c_weights = cw,
      n_per_group = 4, procedure = "bryant_paulson",
      df = 14, contrast_type = "allowance"
    )
    direct <- ci_c_ancova_bp(
      adj_means = adj, s_ancova = s, c_weights = cw,
      n_per_group = 4, df = 14, contrast_type = "allowance"
    )

    expect_equal(via_ci_c_ancova, direct)
  }
)

test_that("procedure = 'bryant_paulson' requires adj_means", {
  expect_error(
    ci_c_ancova(
      contrast = -4.5, s_ancova = sqrt(29), n_per_group = 10,
      procedure = "bryant_paulson"
    ),
    "requires 'adj_means'"
  )
})

test_that("an unknown procedure is rejected", {
  expect_error(
    ci_c_ancova(
      adj_means = c(7.5, 12, 14), s_ancova = sqrt(29), n_per_group = 10,
      procedure = "tukey"
    ),
    "should be one of"
  )
})

test_that(
  base::paste0(
    "ci_c_ancova() requires a positive s_ancova on the contrast and adj_",
    "means paths"
  ),
  {
    # Without s_ancova, recycling a product with NULL can collapse both interval
    # limits onto the estimate of -4.5. Zero gives the same collapse and a
    # negative value reverses the limits.
    args <- list(
      adj_means = c(7.5, 12, 14), c_weights = c(1, -1, 0),
      n_per_group = c(10, 10, 10), cov_means = c(5, 6, 7), SS_within_X = 750
    )
    expect_error(
      do.call(ci_c_ancova, args),
      "standard deviation of the errors of the ANCOVA model"
    )
    expect_error(
      ci_c_ancova(
        contrast = -4.5, c_weights = c(1, -1, 0), n_per_group = 10,
        cov_means = c(5, 6, 7), SS_within_X = 750
      ),
      "standard deviation of the errors of the ANCOVA model"
    )
    for (bad in list(0, -1, NA_real_, Inf, c(1, 2), "1")) {
      expect_error(do.call(ci_c_ancova, c(args, list(s_ancova = bad))),
        "'s_ancova' must be a single positive, finite number",
        info = format(bad)
      )
    }
    # The Bryant-Paulson procedure refuses the same values in the same words.
    expect_error(
      ci_c_ancova(
        adj_means = c(7.5, 12, 14), n_per_group = 10,
        procedure = "bryant_paulson"
      ),
      "standard deviation of the errors of the ANCOVA model"
    )
    expect_error(
      ci_c_ancova(
        adj_means = c(7.5, 12, 14), s_ancova = NA_real_,
        n_per_group = 10, procedure = "bryant_paulson"
      ),
      "'s_ancova' must be a single positive, finite number"
    )
    # A valid s_ancova still gives the interval it did.
    ok <- do.call(ci_c_ancova, c(args, list(s_ancova = 2)))
    se <- 2*sqrt(2/10 + ((5 - 6)^2)/750)
    expect_equal(ok$value, -4.5 + c(-1, 0, 1)*stats::qt(0.975, 26)*se,
      tolerance = 1e-12
    )
  }
)

test_that("the covariate sum of squares retains its argument position", {
  named <- ci_c_ancova(
    -4.5,
    s_ancova = sqrt(29), c_weights = c(1, -1, 0), n_per_group = 10,
    cov_means = c(17, 17.7, 17.4), SS_within_X = 752.5
  )
  positional <- ci_c_ancova(
    -4.5, NULL, sqrt(29), c(1, -1, 0), 10, c(17, 17.7, 17.4), 752.5
  )
  se <- sqrt(29*(2/10 + ((17 - 17.7)^2)/752.5))
  expect_equal(named[["value"]], -4.5 + c(-1, 0, 1)*qt(0.975, 26)*se)
  expect_identical(positional[["value"]], named[["value"]])
})

test_that("both ANCOVA procedures refuse the retired spelling in dots", {
  for (method in c("t", "bryant_paulson")) {
    err <- expect_error(
      ci_c_ancova(SSwithin_x = stop("forced"), procedure = method),
      "Use 'SS_within_X' in place of 'SSwithin_x'",
      class = "dmar_argument_spelling"
    )
    expect_identical(err[["arg"]], "SSwithin_x")
    expect_error(
      ci_c_ancova(SS_within_X = 752.5, SSwithin_x = 753, procedure = method),
      class = "dmar_argument_spelling"
    )
  }
})
