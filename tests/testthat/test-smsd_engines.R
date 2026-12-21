test_that("signed h-statistics agree with products over distinct cases", {
  # Independent product-moment identities. Each factor of a product of
  # population moments gets a distinct sample index.
  x <- c(-2, -1, 0, 1, 2, 3)
  ids <- expand.grid(rep(list(seq_along(x)), 4L))
  ids <- as.matrix(ids[apply(ids, 1L, anyDuplicated) == 0L, ])
  for (offset in c(-4, -0.5, 3)) {
    y <- x + offset
    v <- matrix(y[ids], ncol = 4L)
    m3 <- mean(v[, 1]^3 - 3*v[, 1]^2*v[, 2] +
                 2*v[, 1]*v[, 2]*v[, 3])
    m4 <- mean(v[, 1]^4 - 4*v[, 1]^3*v[, 2] +
                 6*v[, 1]^2*v[, 2]*v[, 3] - 3*apply(v, 1L, prod))
    expect_equal(unbiased_central_moments(y), c(mu_3 = m3, mu_4 = m4),
                 tolerance = 1e-12)
  }
  y <- c(2, 3, 7, 8, 11, 22)
  moments <- unbiased_central_moments(y)
  m <- mean(y)
  s <- sd(y)
  raw <- moments[[2L]]/(4*m^2*s^2) - s^2/(4*m^2) -
    moments[[1L]]/m^3 + (s/m)^4
  expect_equal(cv_asymptotic_variance(y), raw, tolerance = 5e-14)
  expect_equal(cv_asymptotic_variance(rep(4, 6)), 0)
  expect_error(cv_asymptotic_variance(x - mean(x)),
               class = "dmar_mean_nonpositive")
  expect_error(mr_cv(-1:-4, A = 1, sampling_cost = 1),
               class = "dmar_argument_invalid")
  expect_error(unbiased_central_moments(1:3), class = "dmar_argument_invalid")
})

test_that("scaled scores preserve coefficients, variances and decisions", {
  x <- c(2, 3, 7, 8, 11, 22)
  y <- c(-1, 2, 7, 1)
  y2 <- c(5, -4, 1, 3)
  Y <- matrix(c(3, 5, 2, 6, 9, 7, 12, 3, 4, 1, 6, 3), 4)
  val <- function(z) setNames(z$value, z$term)
  stop_cv <- function(unit) {
    mr_cv(x*unit, A = 1450, sampling_cost = 2, verbose = FALSE,
          output = "numeric")
  }
  for (unit in c(2^250, 2^-250)) {
    expect_identical(stop_cv(unit), stop_cv(1))
    expect_identical(cv_asymptotic_variance(x*unit),
                     cv_asymptotic_variance(x))
    expect_equal(smd(y*unit, y2*unit)$value, smd(y, y2)$value,
                 tolerance = 3e-14)
    raw <- val(ci_crossed(Y))
    resc <- val(ci_crossed(Y*unit))
    linear <- c("grand_mean", "se", "half_width", "ci_lower", "ci_upper")
    squared <- c("var_unit", "var_rater", "var_residual", "ms_unit",
                 "ms_rater", "ms_residual")
    expect_equal(resc[linear]/unit, raw[linear], tolerance = 2e-13)
    expect_equal(resc[squared]/unit^2, raw[squared], tolerance = 2e-13)
    expect_equal(resc[["df"]], raw[["df"]], tolerance = 2e-13)
  }
  for (unit in c(2^400, 2^-400)) {
    expect_identical(stop_cv(unit), stop_cv(1))
    expect_identical(cv_asymptotic_variance(x*unit),
                     cv_asymptotic_variance(x))
    expect_error(unbiased_central_moments(x*unit), class = "dmar_numeric_range")
    expect_error(mr_cv(x*unit, A = 100, sampling_cost = 2),
                 class = "dmar_numeric_range")
  }
  expect_equal(smd(mean_1 = 1e100, mean_2 = 0, s_1 = 1e-200, s_2 = 1e-200,
                   n_1 = 4, n_2 = 4)$value/1e300, 1, tolerance = 1e-14)
  expect_error(ci_crossed(Y*2^600), class = "dmar_numeric_range")
})

test_that("MR tables and named numeric evaluations give the same decisions", {
  compare <- function(f, args) {
    fit <- do.call(f, args)
    y <- do.call(f, c(args, list(output = "numeric")))
    expect_identical(names(y), fit$term)
    expect_equal(as.numeric(y), fit$value)
    for (a in c("criterion", "is_satisfied", "variance_unusable")) {
      expect_identical(attr(y, a), attr(fit, a))
    }
  }
  compare(mr_cv, list(data = 1:8, A = 20, sampling_cost = 2))
  compare(mr_cv, list(data = rep(2, 8), A = 20, sampling_cost = 2))
  compare(mr_smd, list(d = 1, n_per_group = 74, A = 1e4, sampling_cost = 2.4))
  compare(mr_smd, list(d = -1, n_per_group = c(80, 74), A = 1e4,
                       sampling_cost = c(2.4, 3)))
  compare(mr_smd, list(pilot = TRUE, A = 102.4, sampling_cost = c(0.1, 1.3),
                       gamma = 0.25))
})

test_that("unequal-cost SMD risk and allocations respect group labels", {
  rule <- function(n, costs, d = 1, design = "auto") {
    mr_smd(A = 10000, d = d, n_per_group = n, sampling_cost = costs,
           output = "numeric", design = design)
  }
  x <- rule(c(80, 74), 2.4)
  expect_identical(round(x[["risk"]], 4), 662.2027)
  expect_identical(round(rule(74, 2.4)[["risk"]], 4), 659.2541)
  y <- rule(c(80, 74), c(2.4, 3))
  rev_y <- rule(c(74, 80), c(3, 2.4), d = -1)
  expect_equal(y[["risk"]], rev_y[["risk"]])
  ids <- c("required_n_1", "required_n_2", "next_n_1", "next_n_2")
  expect_equal(unname(y[ids]), unname(rev_y[ids[c(2, 1, 4, 3)]]))
  # Equation 41 implies the squared denominator in the cheaper group's
  # criterion. Rearranging the derivative gives the same target.
  n <- 80
  n2 <- 1/sqrt(1/n^2 + (3 - 2.4)/10000)
  rhs <- sqrt(10000/2.4)*
    (sqrt(1 + n^2/(2*(n + n2)^2)) + n^(-0.49))
  expect_identical(y[["required_n_1"]], ceiling(rhs))
  expect_identical(y[["required_n_2"]], ceiling(n2))
  a <- mr_smd(A = 102.4, sampling_cost = c(0.1, 1.3), pilot = TRUE,
              gamma = 0.25, output = "numeric")
  expect_equal(unname(a), c(16, 8))
  expect_identical(as.numeric(rule(74, 2.4, design = "equal_cost")),
                   as.numeric(rule(74, 2.4)))
  g <- rule(74, 2.4, design = "group_cost")
  expect_gt(g[["required_n_1"]], ceiling(attr(x, "criterion")[[1L]]))
})

test_that("normal-reference contrast limits use one-sided alpha", {
  for (delta in c(-2, -0.7, 0, 0.8, 2)) {
    for (alpha in c(0.025, 0.05, 0.1)) {
      se <- 0.22
      fit <- equivalence_c(contrast = delta, se = se, df_error = Inf,
                           contrast_lower = 0.7, contrast_upper = 0.8,
                           alpha_level = alpha)
      y <- setNames(fit$value, fit$term)
      ci <- delta + c(-1, 1)*qnorm(1 - alpha)*se
      expect_equal(unname(y[c("ci_lower", "ci_upper")]), ci,
                   tolerance = 3e-14)
      decisions <- c(all(ci > -0.7 & ci < 0.8), ci[1] > -0.7, ci[1] > 0.8,
                     ci[2] < -0.7, ci[2] < 0.8)
      fields <- c("equivalent", "noninferior", "superior", "inferior",
                  "nonsuperior")
      expect_identical(unname(y[fields]), as.numeric(decisions))
      expect_equal(y[["p_tost"]],
                   max(pnorm(-(delta + 0.7)/se), pnorm((delta - 0.8)/se)))
    }
  }
})
