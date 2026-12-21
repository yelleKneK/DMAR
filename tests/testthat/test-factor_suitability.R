test_that(
  base::paste0(
    "sampling adequacy agrees with residual correlations and the ",
    "likelihood ratio"
  ),
  {
    X <- lavaan::HolzingerSwineford1939[paste0("x", 1:6)]
    R <- cor(X)
    n <- nrow(X)
    p <- ncol(X)
    got <- factor_suitability(X)
    r2 <- R^2
    diag(r2) <- 0
    q2 <- matrix(0, p, p)
    for (i in 1:(p - 1L)) for (j in (i + 1L):p) {
      kept <- cbind(1, as.matrix(X[-c(i, j)]))
      value <- cor(lm.fit(kept, X[[i]])$residuals, lm.fit(
        kept,
        X[[j]]
      )$residuals)^2
      q2[i, j] <- q2[j, i] <- value
    }
    expect_equal(got$estimate[1L], sum(r2)/(sum(r2) + sum(q2)))
    expect_equal(got$estimate[2:(p + 1L)], unname(rowSums(r2)/rowSums(r2 + q2)))
    chi <- -(n - 1 - (2*p + 5)/6)*log(det(R))
    expect_equal(tail(got$estimate, 1), chi)
    expect_equal(tail(got$p_value, 1), pchisq(chi, p*(p - 1)/2,
      lower.tail = FALSE
    ))
    X$x1[1] <- NA
    miss <- factor_suitability(X, missing = "pairwise")
    expect_true(is.na(tail(miss$p_value, 1)))
    expect_match(tail(miss$diagnostic, 1), "common Pearson")
    expect_true(is.finite(tail(factor_suitability(X)$p_value, 1)))
  }
)

test_that("reduced spectra use the requested common-factor model", {
  X <- lavaan::HolzingerSwineford1939[paste0("x", 1:6)]
  R <- cor(X)
  for (k in 1:2) {
    ans <- reduced_eigenvalues(cov(X), nrow(X), k)
    model <- factanal(X, k, rotation = "none")
    rr <- R
    diag(rr) <- 1 - model$uniquenesses
    expect_equal(ans$eigenvalue, eigen(rr,
                   symmetric = TRUE, only.values = TRUE
                 )$values)
    expect_equal(attr(ans, "communalities"), diag(rr))
  }
  expect_error(reduced_eigenvalues(R, nrow(X), 4),
    class = "dmar_argument_invalid"
  )
})
