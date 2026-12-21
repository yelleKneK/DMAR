test_that("anchor response weights the conditional slope information", {
  model <- function(par) {
    S <- matrix(c(1, par[2], par[2], 1 + par[2]^2), 2, 2)
    dimnames(S) <- list(c("x", "y"), c("x", "y"))
    list(mean = c(x = 0, y = unname(par[1])), covariance = S)
  }
  par <- c(intercept = 0.6, slope = -0.3)
  z <- sem_fiml_information(par, model, 0.65)
  expect_equal(unname(z$information_expected), 0.65*diag(2), tolerance = 1e-8)
  r <- sem_fiml_information(par, model, c(0, 1))
  cross <- integrate(function(x) x*dnorm(x)*plogis(x), -Inf, Inf)$value
  oracle <- matrix(c(0.5, cross, cross, 0.5), 2)
  expect_equal(unname(r$information_expected), oracle, tolerance = 1e-8)
  expect_gt(cross, 0.15)
  x <- seq(-2, 2, length.out = 21L)
  dat <- cbind(x, y = sin(x))
  dat[1:4, 2] <- NA
  r <- sem_fiml_information(par, model, c(0, 1), dat)
  design <- cbind(1, x[5:21])
  expect_equal(unname(r$information_observed), unname(crossprod(design)),
               tolerance = 1e-6)
  log_anchor <- sum(dnorm(x, log = TRUE))
  log_response <- sum(dnorm(dat[5:21, 2], design %*% par, 1, log = TRUE))
  expect_equal(r$log_likelihood, log_anchor + log_response)
  expect_error(sem_fiml_information(par, model, 1, dat), "Incomplete")
  dat[1, 1] <- NA
  expect_error(sem_fiml_information(par, model, 0.5, dat), "anchor")
})

test_that("a curved coordinate adds the observed score term", {
  model <- function(z) {
    S <- diag(2)
    dimnames(S) <- list(c("x", "y"), c("x", "y"))
    list(mean = c(x = unname(z), y = unname(z^2)), covariance = S)
  }
  data <- cbind(x = c(0.2, 1, 2, 1), y = c(3, 0.4, NA, 0.8))
  theta <- c(location = 0.8)
  info <- sem_fiml_information(theta, model, 0.75, data)
  observed <- !is.na(data[, 2])
  tangent <- nrow(data) + sum(observed)*4*theta^2
  curvature <- 2*sum(theta^2 - data[observed, 2])
  expect_gt(abs(curvature), 1)
  expect_equal(as.numeric(info$information_observed),
               as.numeric(tangent + curvature), tolerance = 2e-5)
  expect_equal(as.numeric(info$information_expected),
               as.numeric(1 + 0.75*4*theta^2), tolerance = 1e-8)
})
