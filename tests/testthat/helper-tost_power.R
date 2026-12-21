# An independent calculation of the TOST power, integrating over the
# estimated difference rather than over the error standard deviation (the
# order power_equivalence_md() uses). With D ~ N(effect, (sd k)^2), k =
# sqrt(2 / n), and S^2 / sd^2 ~ chi square on df / df, both one-sided tests
# reject when D - t S k > lower and D + t S k < upper, that is when
# S < min(D - lower, upper - D) / (t k), whose probability given D is a chi
# square probability. Everything is on the analysis scale.
tost_power_by_difference <- function(alpha, lower, upper, effect, sd, n, df) {
  k <- sqrt(2/n)
  tq <- stats::qt(1 - alpha, df)
  f <- function(d) {
    c_max <- pmin(d - lower, upper - d)/(tq*k)
    stats::dnorm(d, effect, sd*k)*stats::pchisq(df*((c_max/sd)^2), df)
  }
  stats::integrate(f, lower, upper, rel.tol = 1e-12, abs.tol = 0)[["value"]]
}
