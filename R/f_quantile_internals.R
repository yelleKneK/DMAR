# The central F quantile, computed exactly where R's qf() is not.
#
# R's qf() (src/nmath/qf.c) inverts the F distribution through qbeta() only
# while both degrees of freedom are at most 400,000. With df1 <= df2 and df2
# above that it returns qchisq(p, df1)/df1, the quantile of F(df1, Inf), and
# with df1 above it and df1 > df2 it returns df2/qchisq(1 - p, df2), the
# quantile of F(Inf, df2). Each leaves out the sampling variability of one
# mean square, which is not small when both degrees of freedom are large:
# with df1 = 150,000 and df2 = 600,000, P(F <= qf(.975, df1, df2)) is .9601.
# Feldt's interval for coefficient alpha with five items (df2 = 4 df1, past
# the switch from N = 100,002) is then narrower by the factor sqrt(4/5) and
# covers .920 at every N. pf() calls pbeta() at every finite df and is exact
# there; only the quantile approximates.
#
# .qf_exact() returns stats::qf() while both degrees of freedom are at most
# 4e5 or either is infinite, where qf()'s two formulas are the limiting
# distributions themselves, so no quantile below the switch changes. Beyond
# it, X ~ Beta(df1/2, df2/2) gives (df2/df1) X/(1 - X) ~ F(df1, df2), an
# increasing map, so the quantile is (df2/df1) x/(1 - x) with x the beta
# quantile in the same tail. With df1 > df2 the mirror 1 - X ~
# Beta(df2/2, df1/2) is inverted in the other tail instead. Either way the
# beta variable inverted has a mean of at most 1/2, so that neither x/(1 - x)
# nor (1 - y)/y is formed from a number close to 1.
#
# Every central F quantile in R/ comes from here; the noncentral qf()
# approximates only beyond df2 = 1e8 (src/nmath/qnf.c) and is called
# directly. p, df1, and df2 recycle as in qf(), and the result keeps the
# attributes qf() gives it.
#
# Over df1 and df2 in {0.3, 1, 2, 3, 5, 10, 30, 100, 1e3, 1e4, 1e5, 4e5,
# 400001, 6e5, 1e6, 1e7, 1e8, 1e9, 1e12} with the larger above 4e5, p from
# 1e-12 to .999, and both tails (6,510 points), pf() puts the requested tail
# at the returned quantile within 1.6e-12 of its size with at most 1e6
# degrees of freedom, 1.5e-11 with 1e8, and 8e-10 with 1e12, where the
# quantile lies within about 1e-5 of 1 and the spacing of doubles limits it.
# Below the switch the result is identical to qf() over the same grid (4,320
# points).
.qf_exact <- function(p, df1, df2, lower_tail = TRUE) {
  value <- stats::qf(p, df1, df2, lower.tail = lower_tail)
  n <- length(value)
  if (n == 0L) {
    return(value)
  }
  p <- rep_len(p, n)
  df1 <- rep_len(df1, n)
  df2 <- rep_len(df2, n)
  beyond <- !is.na(p) & p >= 0 & p <= 1 & is.finite(df1) & is.finite(df2) &
    df1 > 0 & df2 > 0 & pmax(df1, df2) > 4e5
  i <- which(beyond & df1 <= df2)
  if (length(i) > 0L) {
    x <- stats::qbeta(p[i], df1[i]/2, df2[i]/2, lower.tail = lower_tail)
    value[i] <- (df2[i]/df1[i])*x/(1 - x)
  }
  i <- which(beyond & df1 > df2)
  if (length(i) > 0L) {
    y <- stats::qbeta(p[i], df2[i]/2, df1[i]/2, lower.tail = !lower_tail)
    value[i] <- (df2[i]/df1[i])*(1 - y)/y
  }
  value
}
