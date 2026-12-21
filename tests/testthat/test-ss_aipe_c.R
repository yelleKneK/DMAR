test_that(
  "ss_aipe_c() returns a 1-row tidy data frame with necessary_n_per_group",
  {
    result <- ss_aipe_c(
      true_var_error = 4, c_weights = c(1, -0.5, -0.5),
      width = 0.5
    )
    expect_s3_class(result, "data.frame")
    expect_named(result, c("term", "value", "conf_level", "result_id"))
    expect_equal(result$term, "necessary_n_per_group")
  }
)

test_that("ss_aipe_c() requires a larger n for larger error variance", {
  skip_on_cran() # The extended validation grid runs in the full local suite.
  n_small <- ss_aipe_c(
    true_var_error = 1, c_weights = c(1, -0.5, -0.5),
    width = 0.5
  )$value
  n_large <- ss_aipe_c(
    true_var_error = 9, c_weights = c(1, -0.5, -0.5),
    width = 0.5
  )$value
  expect_lt(n_small, n_large)
})

test_that(
  "ss_aipe_c() floors an impossibly wide target at the admissible minimum",
  {
    skip_on_cran() # The extended validation grid runs in the full local suite.
    # Even with an enormous target width, a design with n = 1
    # cannot estimate the within-group error variance (df = J * (n - 1) =
    # 0). The
    # smallest admissible design is n = 2 per group.
    r <- ss_aipe_c(
      true_var_error = 40, c_weights = c(1, -0.5, -0.5),
      width = 100
    )
    expect_equal(r$value[r$term == "necessary_n_per_group"], 2)
  }
)

test_that("ss_aipe_c() validates its boundary inputs", {
  expect_error(ss_aipe_c(
    true_var_error = 40, c_weights = c(1, -0.5, -0.5),
    width = 3, conf_level = 1.2
  ), "conf_level")
  expect_error(ss_aipe_c(
    true_var_error = 40, c_weights = c(1, -0.5, -0.5),
    width = 0
  ), "width")
  expect_error(ss_aipe_c(
    true_var_error = 40, c_weights = c(1, -0.5, -0.5),
    width = Inf
  ), "width")
  expect_error(ss_aipe_c(
    true_var_error = -1, c_weights = c(1, -0.5, -0.5),
    width = 3
  ), "error variance")
  expect_error(ss_aipe_c(
    true_var_error = 40, c_weights = c(1, -0.5, -0.5),
    width = 3, assurance = 1.5
  ), "assurance")
})

## The kurtosis argument changes the effective degrees of freedom. Use the
## reference search and its iteration cap to compare both completed plans and
## refusals at true_kurtosis = 0. For other values, use the independent
## expression nu = 2 / (2 / df + kappa / (n J)).
.ss_aipe_c_reference_n <- function(error_variance, c_weights, width,
                                   conf_level, assurance, kurtosis = NULL) {
  alpha <- 1 - conf_level
  J <- length(c_weights)
  sigma <- sqrt(error_variance)
  n <- ((sigma^2)*4*((qnorm(1 - alpha/2))^2)*sum(c_weights^2))/(width^2)
  tol <- 1e-6
  dif <- tol + 1
  iter <- 0L
  while (dif > tol) {
    iter <- iter + 1L
    if (iter > 10000L) {
      # The iteration does not settle: the plan is the smallest whole n of
      # at least 2 whose interval, at the assurance's quantile of the error
      # variance where one is given, is no wider than the width.
      for (m in 2:100000) {
        df <- m*J - J
        multiplier <- if (is.null(assurance)) {
          1
        } else if (is.null(kurtosis)) {
          qchisq(assurance, df)/df
        } else {
          nu <- 2/(2/df + kurtosis/(m*J))
          qchisq(assurance, nu)/nu
        }
        ci_width <- 2*qt(1 - alpha/2, df)*sigma*
          sqrt(multiplier*sum(c_weights^2)/m)
        if (ci_width <= width) {
          return(as.numeric(m))
        }
      }
    }
    n_p <- n
    df <- max(n, 2)*J - J
    multiplier <- if (is.null(assurance)) {
      1
    } else if (is.null(kurtosis)) {
      qchisq(assurance, df)/df
    } else {
      nu <- 2/(2/df + kurtosis/(max(n, 2)*J))
      qchisq(assurance, nu)/nu
    }
    n <- if (is.null(assurance)) {
      ((sigma^2)*4*((qt(1 - alpha/2, df))^2)*sum(c_weights^2))/(width^2)
    } else {
      (((sigma^2)*4*((qt(1 - alpha/2, df))^2)*sum(c_weights^2))/(width^2))*
        multiplier
    }
    dif <- abs(n - n_p)
  }
  max(ceiling(n), 2L)
}

test_that(
  "ss_aipe_c() with the default kurtosis reproduces the documented example",
  {
    # The first help example requires 114 per group.
    expect_identical(
      ss_aipe_c(
        true_var_error = 40, c_weights = c(1, -0.5, -0.5), width = 3,
        assurance = 0.90
      )$value,
      114
    )
    expect_identical(
      ss_aipe_c(
        true_var_error = 40, c_weights = c(1, -0.5, -0.5), width = 3,
        assurance = 0.90, true_kurtosis = 0
      )$value,
      114
    )
  }
)

test_that(
  base::paste0(
    "ss_aipe_c() with true_kurtosis = 0 is identical to the reference ",
    "search on a grid"
  ),
  {
    skip_on_cran() # The extended validation grid runs in the full local suite.
    # The plan of the fixed-point search, or, where a target so wide that the
    # search straddles the floor of 2 per group keeps it from settling, the
    # plan counted directly from the width of the interval.
    outcome <- function(expr) {
      tryCatch(expr, error = function(e) paste("error:", conditionMessage(e)))
    }
    weights <- list(
      c(1, -1), c(1, -0.5, -0.5), c(0.5, 0.5, -0.5, -0.5),
      c(1, 0, 0, 0, -1)
    )
    assurances <- list(NULL, 0.3, 0.6, 0.8, 0.9, 0.99)
    for (w in weights) {
      for (a in assurances) {
        for (ev in c(0.5, 4, 40)) {
          for (wd in c(0.5, 2, 6, 100)) {
            for (cl in c(0.90, 0.95, 0.99)) {
              reference <- outcome(.ss_aipe_c_reference_n(ev, w, wd, cl, a))
              label <- paste0(
                "true_var_error = ", ev, ", c_weights = (",
                paste(w, collapse = ", "), "), width = ", wd,
                ", conf_level = ", cl, ", assurance = ",
                if (is.null(a)) "NULL" else a
              )
              expect_identical(
                outcome(ss_aipe_c(
                  true_var_error = ev, c_weights = w, width = wd,
                  conf_level = cl, assurance = a
                )$value),
                reference,
                label = label
              )
              expect_identical(
                outcome(ss_aipe_c(
                  true_var_error = ev, c_weights = w, width = wd,
                  conf_level = cl, assurance = a,
                  true_kurtosis = 0
                )$value),
                reference,
                label = label
              )
            }
          }
        }
      }
    }
  }
)

test_that(
  "ss_aipe_c() computes the effective degrees of freedom the help states",
  {
    skip_on_cran()
    for (k in c(-1.9, -1.2, -0.5, 0.5, 1, 6)) {
      for (w in list(c(1, -1), c(1, -0.5, -0.5))) {
        for (a in c(0.6, 0.8, 0.95)) {
          expect_equal(
            ss_aipe_c(
              true_var_error = 4, c_weights = w, width = 1,
              assurance = a, true_kurtosis = k
            )$value,
            .ss_aipe_c_reference_n(4, w, 1, 0.95, a, kurtosis = k),
            label = paste0(
              "kurtosis = ", k, ", J = ", length(w),
              ", assurance = ", a
            )
          )
        }
      }
    }
  }
)

test_that(
  "ss_aipe_c() plans more per group as the kurtosis of the errors grows",
  {
    kappas <- c(-1.99, -1.2, 0, 1, 3, 10)
    n_80 <- vapply(kappas, function(k) {
      ss_aipe_c(
        true_var_error = 1, c_weights = c(1, -1), width = 0.8,
        assurance = 0.80, true_kurtosis = k
      )[["value"]]
    }, numeric(1))
    expect_true(all(diff(n_80) >= 0))
    expect_lt(n_80[1], n_80[3])
    expect_gt(n_80[6], n_80[3])
    # Below an assurance of one half the chi square quantile falls under its
    # degrees of freedom, so a more variable S^2 makes the target easier to
    # meet at that probability and the order reverses.
    n_30 <- vapply(kappas, function(k) {
      ss_aipe_c(
        true_var_error = 1, c_weights = c(1, -1), width = 0.8,
        assurance = 0.30, true_kurtosis = k
      )[["value"]]
    }, numeric(1))
    expect_true(all(diff(n_30) <= 0))
  }
)

test_that("ss_aipe_c() leaves the expected width plan untouched by kurtosis", {
  base <- ss_aipe_c(
    true_var_error = 4, c_weights = c(1, -0.5, -0.5),
    width = 0.5
  )$value
  for (k in c(-1.5, 1, 20)) {
    expect_identical(
      ss_aipe_c(
        true_var_error = 4, c_weights = c(1, -0.5, -0.5),
        width = 0.5, true_kurtosis = k
      )$value,
      base
    )
  }
})

test_that("ss_aipe_c() validates kurtosis", {
  for (bad in list(-2, -3, NA_real_, Inf, c(0, 1), "1", NULL)) {
    expect_error(
      ss_aipe_c(
        true_var_error = 40, c_weights = c(1, -0.5, -0.5), width = 3,
        assurance = 0.90, true_kurtosis = bad
      ),
      "kurtosis",
      label = deparse(bad)
    )
  }
  # Validated without an assurance too, where it has no effect, so a
  # mistyped value is not silently ignored.
  expect_error(
    ss_aipe_c(
      true_var_error = 40, c_weights = c(1, -0.5, -0.5), width = 3,
      true_kurtosis = -5
    ),
    "kurtosis"
  )
})

test_that(
  "a plan made with a nonzero kurtosis records it and says so under the table",
  {
    skip_on_cran()
    # The default kurtosis and a plan without assurance add no extra
    # attribute or
    # output row.
    expected <- DMAR:::.as_dmar_tbl(
      data.frame(term = "necessary_n_per_group", value = 114),
      conf_level = 0.95, subclass = "dmar_ss_aipe",
      planning_inputs = list(true_var_error = 40, c_weights = c(1, -0.5, -0.5),
                             width = 3, assurance = 0.90)
    )
    plan <- function(...) {
      ss_aipe_c(
        true_var_error = 40, c_weights = c(1, -0.5, -0.5), width = 3,
        ...
      )
    }
    expect_identical(plan(assurance = 0.90), expected)
    expect_identical(plan(assurance = 0.90, true_kurtosis = 0), expected)
    expect_identical(plan(true_kurtosis = 1), plan())
    expect_null(attr(plan(true_kurtosis = 1), "true_kurtosis"))
    expect_false(any(grepl(
      "kurtosis",
      utils::capture.output(print(plan(assurance = 0.90)))
    )))
    expect_false("true_kurtosis" %in% names(generics::glance(plan(
      assurance =
        0.90
    ))))

    for (k in c(-1.2, 1)) {
      out <- plan(assurance = 0.90, true_kurtosis = k)
      # The table keeps its one row and its class.
      expect_named(out, c("term", "value", "conf_level", "result_id"))
      expect_identical(out$term, "necessary_n_per_group")
      expect_identical(class(out), class(expected))
      expect_identical(attr(out, "true_kurtosis"), k)
      expect_output(print(out), paste0(
        "The assurance allows for errors with an excess kurtosis of ",
        format(k), " (normal errors have 0)."
      ), fixed = TRUE)
      gl <- generics::glance(out)
      expect_identical(gl$estimate, out$value)
      expect_identical(gl$true_kurtosis, k)
    }
    # The line shows the value to three significant digits; the attribute
    # keeps it at full precision.
    out <- plan(assurance = 0.90, true_kurtosis = -0.9045304)
    expect_identical(attr(out, "true_kurtosis"), -0.9045304)
    expect_output(print(out), "an excess kurtosis of -0.905 (normal",
      fixed = TRUE
    )
  }
)

test_that("ss_aipe_c() plans where the fixed-point iteration does not settle", {
  # With four groups, weights of 1/2 and -1/2, an error variance of 1, a
  # width of 3, and a 90 percent interval, the iteration alternates between
  # about 1.99 and 2.02 per group. The plan is the smallest whole n of at
  # least 2 whose interval is no wider than the width, counted here
  # directly from the width of the interval for the contrast.
  oracle <- function(var_error, w, width, conf_level, assurance = NULL) {
    J <- length(w)
    for (n in 2:10000) {
      df <- J*(n - 1)
      factor <- if (is.null(assurance)) 1 else stats::qchisq(assurance, df)/df
      ci_width <- 2*stats::qt(1 - (1 - conf_level)/2, df)*
        sqrt(var_error*factor*sum(w^2)/n)
      if (ci_width <= width) {
        return(n)
      }
    }
  }
  w <- c(0.5, 0.5, -0.5, -0.5)
  expect_equal(ss_aipe_c(1, w, width = 3, conf_level = 0.90)$value, 3)
  expect_equal(
    ss_aipe_c(1, w, width = 3, conf_level = 0.90)$value,
    oracle(1, w, 3, 0.90)
  )
  expect_equal(
    ss_aipe_c(1, w, width = 3, conf_level = 0.90, assurance = 0.80)$value,
    oracle(1, w, 3, 0.90, assurance = 0.80)
  )
  # Ordinary plans, where the iteration settles, agree with the count.
  for (width in c(0.5, 1, 2)) {
    for (cl in c(0.90, 0.95, 0.99)) {
      expect_equal(
        ss_aipe_c(1, w, width = width, conf_level = cl)$value,
        oracle(1, w, width, cl)
      )
    }
  }
})
