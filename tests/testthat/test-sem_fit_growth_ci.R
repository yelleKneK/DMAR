test_that("growth RMSEA reproduces Lai's moment calculations on Demo.growth", {
  model <- "i =~ 1*t1 + 1*t2 + 1*t3 + 1*t4
            s =~ 0*t1 + 1*t2 + 2*t3 + 3*t4"
  fit <- lavaan::growth(model, data = lavaan::Demo.growth)
  # W2 and W3 from the author's published supplemental R implementation.
  w2 <- sem_fit_growth_ci(fit, method = "W2")
  w3 <- sem_fit_growth_ci(fit)
  expect_equal(w2$value, c(0, 0.03940774, 0.08345951), tolerance = 1e-6)
  expect_equal(w3$value, c(0, 0.03940774, 0.08150362), tolerance = 1e-6)
  expect_equal(w3$term, c("ci_lower", "rmsea", "ci_upper"))
  expect_equal(attr(w3, "ci_method"), "W3")
  expect_equal(attr(w3, "conf_level"), 0.9)
  expect_equal(unname(attr(w3, "discrepancy")["df"]), 5)
  expect_gt(w3$value[3], sem_fit_growth_ci(fit, method = "W1")$value[3])
  expect_gt(sem_fit_growth_ci(fit, conf_level = 0.95)$value[3], w3$value[3])
  robust <- lavaan::growth(model, data = lavaan::Demo.growth, estimator = "MLM")
  expect_equal(sem_fit_growth_ci(robust)$value, w3$value, tolerance = 1e-6)

  no_test <- lavaan::growth(model, data = lavaan::Demo.growth, test = "none")
  expect_equal(sem_fit_growth_ci(no_test)$value, w3$value, tolerance = 1e-6)

  # These encode the same linear constraint using two lavaan interfaces.
  equal_label <- paste(model, "t1 ~~ a*t1\nt2 ~~ a*t2", sep = "\n")
  equal_rule <- paste(model, "t1 ~~ a*t1\nt2 ~~ b*t2\na == b", sep = "\n")
  fit_label <- lavaan::growth(equal_label, data = lavaan::Demo.growth)
  fit_rule <- lavaan::growth(equal_rule, data = lavaan::Demo.growth)
  expect_equal(
    unname(attr(sem_fit_growth_ci(fit_rule), "discrepancy")["df"]),
    6
  )
  expect_equal(sem_fit_growth_ci(fit_label)$value,
    sem_fit_growth_ci(fit_rule)$value,
    tolerance = 1e-6
  )
})

test_that("growth RMSEA curvature matches a closed-form profiled likelihood", {
  # For a fixed zero mean and unstructured covariance, the fitted covariance
  # is S + m m' and the minimized normal discrepancy is log(1 + m' S^-1 m).
  set.seed(380)
  z <- rnorm(120)
  d <- data.frame(x = 0.7 + z, y = rexp(120) - 0.8 + 0.2*z)
  fit <- lavaan::lavaan("x ~ 0*1\ny ~ 0*1\nx ~~ x\ny ~~ y\nx ~~ y",
    data = d, meanstructure = TRUE
  )
  actual <- attr(sem_fit_growth_ci(fit), "discrepancy")
  n <- nrow(d)
  x <- scale(as.matrix(d), center = TRUE, scale = FALSE)
  S <- crossprod(x)/n
  moments <- c(colMeans(d), S[lower.tri(S, diag = TRUE)])
  profile_discrepancy <- function(t) {
    cov <- matrix(t[c(3, 4, 4, 5)], 2)
    log1p(drop(crossprod(t[1:2], solve(cov, t[1:2]))))
  }
  directions <- diag(5)*1e-4
  g <- vapply(seq_len(5), function(j) {
    (profile_discrepancy(moments + directions[, j]) -
       profile_discrepancy(moments - directions[, j]))/2e-4
  }, numeric(1))
  H <- outer(seq_len(5), seq_len(5), Vectorize(function(i, j) {
    v <- directions[, i]
    w <- directions[, j]
    (profile_discrepancy(moments + v + w) - profile_discrepancy(moments + v -
                                                                  w) -
      profile_discrepancy(moments - v + w) + profile_discrepancy(
      moments - v - w
    ))/4e-8
  }))
  gamma <- as.matrix(lavaan::lavInspect(fit, "gamma"))
  HG <- H %*% gamma
  bias <- sum(diag(HG))/(2*n)
  v1 <- drop(crossprod(g, gamma %*% g))/n
  v2 <- v1 + sum(diag(HG %*% HG))/(2*n^2)
  expected <- c(profile_discrepancy(moments), bias, v1, v2)
  expect_equal(
    unname(actual[c(
      "observed", "bias", "variance_1",
      "variance_2"
    )]),
    expected,
    tolerance = 1e-6
  )
})

test_that("growth RMSEA reports unsupported designs using DMAR conditions", {
  model <- "i =~ 1*t1 + 1*t2 + 1*t3 + 1*t4
            s =~ 0*t1 + 1*t2 + 2*t3 + 3*t4"
  d <- lavaan::Demo.growth
  expect_error(sem_fit_growth_ci(NULL), class = "dmar_argument_invalid")
  missing <- d
  missing$t2[1] <- NA_real_
  fits <- list(
    lavaan::growth(model, data = missing, missing = "fiml"),
    lavaan::growth(model,
      data = transform(d, batch = rep(1:100, each = 4)),
      cluster = "batch"
    ),
    lavaan::growth(model, data = d, likelihood = "wishart"),
    lavaan::growth(model,
      sample.cov = cov(d[, 1:4]), sample.mean = colMeans(d[
        ,
        1:4
      ]),
      sample.nobs = nrow(d)
    )
  )
  for (constraint in c("a > b", "a == b*b")) {
    model_c <- paste(model, "t1 ~~ a*t1", "t2 ~~ b*t2", constraint, sep = "\n")
    fits <- c(fits, list(lavaan::growth(model_c, data = d, test = "none")))
  }
  for (fit in fits) {
    expect_error(sem_fit_growth_ci(fit), class = "dmar_argument_invalid")
  }
})
