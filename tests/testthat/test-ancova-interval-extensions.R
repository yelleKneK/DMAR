test_that(
  "random-covariate t intervals reproduce Li et al.'s four IQ examples",
  {
    fit <- function(point, value = NULL, data = pygmalion) {
      ci_ete(data, "iq_8", "treatment", "iq_pre", c("Bloomer", "Control"),
        point,
        fixed_value = value
      )
    }
    mean <- fit("sample_mean")
    expect_equal(mean$value[2], 3.969866, tolerance = 1e-6)
    expect_equal(mean$value[4], 1.87561, tolerance = 1e-5)
    expect_equal(mean$value[6], 306)
    plus <- fit("mean_plus_sd")
    minus <- fit("mean_minus_sd")
    expect_lt(max(abs(plus$value[c(1, 3)] - c(2.2917, 12.7819))), 0.0001)
    expect_lt(max(abs(minus$value[c(1, 3)] - c(-4.8422, 5.6480))), 0.0001)
    known <- fit("known_population_mean", 100)
    expect_lt(max(abs(known$value[c(1, 2, 3, 4)] -
                        c(0.5817, 4.2631, 7.9444, 1.87085))), 0.0001)
    # An arbitrary 100 with estimated covariate moments is a different design.
    unknown <- fit("fixed", 100)
    expect_gt(unknown$value[4], known$value[4])
    d <- pygmalion
    m <- lm(iq_8 ~ treatment*iq_pre, data = d)
    beta <- coef(m)
    summary_fit <- ci_ete(
      estimate = unknown$value[2], error_variance = sigma(
        m
      )^2,
      var_Z = var(d$iq_pre), n_1 = 64, n_2 = 246,
      reg_coef_1 = beta[3] + beta[4], reg_coef_2 = beta[3],
      mean_Z = mean(d$iq_pre), covariate_value = "fixed",
      fixed_value = 100
    )
    expect_equal(summary_fit$value, unknown$value)
    swapped <- ci_ete(d, "iq_8", "treatment", "iq_pre")
    expect_equal(swapped$value[1:3], -rev(mean$value[1:3]))
    z <- rbind(d, d[1, ])
    z$iq_8[nrow(z)] <- NA
    expect_equal(fit("sample_mean", data = z)$value, mean$value)
    expect_error(fit("fixed"), class = "dmar_argument_invalid")
    expect_error(fit("sample_mean", 25), class = "dmar_argument_invalid")
  }
)

test_that("MDK and original Bryant-Paulson reproduce the depression example", {
  d <- depression_bdi
  m <- lm(bdi_post ~ condition + bdi_pre, d)
  groups <- levels(d$condition)
  x <- as.numeric(tapply(d$bdi_pre, d$condition, mean))
  n <- as.numeric(table(d$condition))
  grid <- data.frame(condition = groups, bdi_pre = mean(d$bdi_pre))
  adj <- drop(predict(m, grid))
  sx <- sum(resid(lm(bdi_pre ~ condition, d))^2)
  C <- as.numeric(groups == "ssri") - as.numeric(groups == "placebo")
  args <- list(
    adj_means = adj, s_ancova = sigma(m), c_weights = C,
    n_per_group = n
  )
  bp <- do.call(ci_c_ancova_bp, args)
  md <- do.call(ci_c_ancova_bp, c(args, list(
    se_method = "MDK", cov_means = x,
    SS_within_X = sx
  )))
  expect_lt(max(abs(c(bp$ci_lower, bp$ci_upper) - c(-10.564, 1.668))), 0.001)
  expect_lt(max(abs(c(md$ci_lower, md$ci_upper) - c(-10.574, 1.678))), 0.001)
  expect_identical(attr(md, "ci_method"), "MDK_equations_9.37_9.41")
  # Fixed-design covariance from an ordinary linear model yields the book SE.
  X <- model.matrix(delete.response(terms(m)), grid,
    contrasts.arg =
      m$contrasts,
    xlev = m$xlevels
  )
  L <- drop(crossprod(X, C))
  ref <- sqrt(drop(crossprod(L, vcov(m) %*% L)))
  expect_equal(md$ci_upper - md$estimate, ref*attr(md, "critical_value")/sqrt(
    2
  ))
  via <- do.call(ci_c_ancova, c(args, list(
    procedure = "bryant_paulson",
    se_method = "MDK", cov_means = x, SS_within_X = sx
  )))
  expect_identical(via, md)
  expect_error(do.call(ci_c_ancova_bp, c(args, list(se_method = "MDK"))),
    class = "dmar_argument_invalid"
  )
})
