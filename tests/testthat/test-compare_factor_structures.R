test_that(
  "the three refits on Holzinger and Swineford reveal the visual Heywood case",
  {
    skip_if_not_installed("lavaan")
    sets <- list(
      visual = paste0("x", 1:3), textual = paste0("x", 4:6),
      speed = paste0("x", 7:9)
    )
    x <- lavaan::HolzingerSwineford1939
    ans <- compare_factor_structures(x, sets)
    expect_equal(ans$status, c("proper", "anomalous", "proper"))
    expect_match(ans$diagnostic[2], "Item x1 in facet visual")
    measurement <- vapply(names(sets), function(f) {
      paste(
        f, "=~",
        paste(sets[[f]],
          collapse = " + "
        )
      )
    }, character(1L))
    general <- paste("general =~", paste(unlist(sets), collapse = " + "))
    cfa <- lavaan::cfa(unname(measurement),
      data = x, meanstructure = TRUE,
      missing = "ml"
    )
    bf <- suppressWarnings(lavaan::cfa(unname(c(general, measurement)),
      data = x,
      orthogonal = TRUE, std.lv = TRUE, meanstructure = TRUE, missing = "ml"
    ))
    so <- lavaan::cfa(
      unname(c(
        measurement,
        "general =~ visual + textual + speed"
      )),
      data = x, meanstructure = TRUE, missing = "ml"
    )
    expect_equal(ans$chi_square, vapply(list(cfa, bf, so), function(fit) {
      unname(lavaan::fitMeasures(fit, "chisq"))
    }, numeric(1)), tolerance = 1e-5)
    expect_equal(ans$logLik, vapply(
      list(cfa, bf, so), function(fit) {
        as.numeric(
          lavaan::logLik(fit)
        )
      },
      numeric(1)
    ), tolerance = 1e-6)
    L <- lavaan::lavInspect(bf, "est")$lambda
    V <- lavaan::fitted(bf)$cov
    expect_equal(ans$omega_h[2], sum(L[, "general"])^2/sum(V), tolerance = 1e-5)
    std <- lavaan::lavInspect(bf, "std")$lambda
    expect_equal(ans$ecv[2], sum(std[, "general"]^2)/sum(std^2),
      tolerance = 1e-5
    )
    ii <- attr(ans, "indices")
    for (f in names(sets)) {
      i <- sets[[f]]
      specific <- sum(L[i, f])^2/sum(V[i, i])
      expect_equal(
        ii$estimate[ii$model == "bifactor" & ii$term == paste0(
          "omega_HS_", f
        )],
        specific,
        tolerance = 1e-5
      )
    }
    expect_equal(ans$puc[-1], rep(0.75, 2))
    expect_equal(nrow(attr(
      attr(ans, "models")$second_order,
      "schmid_leiman"
    )), 9L)
    from_fit <- compare_factor_structures(cfa)
    expect_equal(from_fit$chi_square, ans$chi_square, tolerance = 1e-6)
    expect_equal(from_fit$AIC, ans$AIC, tolerance = 1e-6)
    expect_error(compare_factor_structures(x, sets[1:2]),
      class = "dmar_argument_invalid"
    )
    sets$speed[2] <- "x2"
    expect_error(compare_factor_structures(x, sets), class = "dmar_refusal")
    residual <- lavaan::cfa(c(unname(measurement), "x1 ~~ x2"), data = x)
    expect_error(compare_factor_structures(residual),
      class = "dmar_argument_invalid"
    )
  }
)

test_that(
  "proper and anomalous bifactor designs reproduce their generating indices",
  {
    skip_if_not_installed("lavaan")
    groups <- rep(1:3, each = 4L)
    general <- c(
      0.38, 0.55, 0.69, 0.46, 0.54, 0.38,
      0.63, 0.68, 0.56, 0.63, 0.37, 0.49
    )
    specific <- rep(c(0.62, 0.41, 0.27, 0.52), 3L)
    specific_cols <- vapply(
      1:3, function(k) specific*(groups == k), numeric(length(specific))
    )
    L <- cbind(general, specific_cols)
    sets <- split(paste0("x", seq_along(general)), factor(groups, labels = c(
      "a",
      "b", "c"
    )))
    theta <- 1 - rowSums(L^2)
    set.seed(617)
    z <- scale(matrix(stats::rnorm(7200), 600, 12))
    z <- z %*% solve(chol(stats::cov(z)))*sqrt(600/599)
    for (anomaly in c(FALSE, TRUE)) {
      if (anomaly) theta[1] <- -0.02
      V <- tcrossprod(L) + diag(theta)
      x <- as.data.frame(z %*% chol(V))
      names(x) <- unlist(sets)
      ans <- compare_factor_structures(x, sets)
      expect_identical(ans$status[2], if (anomaly) "anomalous" else "proper")
      if (anomaly) expect_match(ans$diagnostic[2], "x1 in facet a")
      expect_equal(ans$chi_square[2], 0, tolerance = 1e-5)
      expect_equal(ans$omega_h[2], sum(general)^2/sum(V), tolerance = 1e-5)
      p <- L/sqrt(diag(V))
      expect_equal(ans$ecv[2], sum(p[, 1]^2)/sum(p^2), tolerance = 1e-5)
    }
  }
)

test_that("an item residual in the correlated CFA names its source facet", {
  sets <- list(visual = paste0("x", 1:3), textual = paste0("x", 4:6))
  tab <- data.frame(term = c("psi_visual_2", "psi_textual_3"), estimate = c(
    -0.1,
    0.25
  ))
  expect_match(.structures_diagnostic(tab, sets), "Item x2 in facet visual")
})
