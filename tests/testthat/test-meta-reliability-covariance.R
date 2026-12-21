test_that(
  "estimated reliability covariance propagates the entire joint uncertainty",
  {
    nm <- c("r", "reliability_x", "reliability_y")
    x <- c(0.3, 0.8, 0.88)
    S <- crossprod(matrix(c(1, 0.3, 0.19, 0, 0.7, -0.17, 0.1, 0, 0.5), 3))/500
    dimnames(S) <- list(nm, nm)
    transform <- function(u) atanh(u[1]/sqrt(u[2]*u[3]))
    h <- 1e-6
    g <- vapply(seq_len(3), function(i) {
      d <- diag(3)[, i]*h
      (transform(x + d) - transform(x - d))/(2*h)
    }, numeric(1))
    v <- drop(crossprod(g, S %*% g))
    run <- function(S) {
      meta_r(c(0.3, 0.3), c(90, 150), 0.8, 0.88,
        method = "fe",
        hartung_knapp = FALSE, sampling_covariance = list(S, S)
      )
    }
    expect_equal(attr(run(S), "sampling_variances"), rep(v, 2),
      tolerance = 1e-8
    )
    expect_equal(attr(run(S[3:1, c(2, 1, 3)]), "sampling_variances"), rep(v, 2),
      tolerance = 1e-8
    )
    expect_error(run(unname(S)), class = "dmar_refusal")
    bad <- S
    bad[1, 2] <- 10
    expect_error(run(bad))
    bad[2, 1] <- 10
    expect_error(run(bad))
    expect_error(meta_r(c(0.3, 0.2), c(90, 150), sampling_covariance = list(
      S,
      S
    )))
  }
)
