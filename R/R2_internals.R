# =============================================================================
#  Internal helpers for the squared multiple correlation coefficient family
# =============================================================================
#
# Helpers shared by exported R^2 functions:
#
#   ci_R2()                     -- CI for rho^2 (the exact distribution of
#                                  the sample R^2 for random predictors,
#                                  noncentral F for fixed)
#   ss_power_R2()               -- sample size for the omnibus test of R^2
#   ss_power_R2_change()        -- sample size for the test of a change in R^2
#   ss_power_R2_sensitivity()   -- Monte Carlo sensitivity analysis for power
#
# Nothing in this file is exported. Names are dot-prefixed by convention to
# mark them as internal; a knowledgeable user can reach them via DMAR:::.name
# for inspection, but they are not part of the package's public API and their
# signatures may change.
#
# Layout:
#   (A) The distribution of the sample R^2 with random predictors (Fisher,
#       1928; Gurland, 1968): .random_R2_cdf, .random_R2_window,
#       .random_R2_series, .random_R2_inversion, .random_R2_quantile
#   (B) The confidence limits for rho^2 that invert (A): .random_R2_limit
#   (C) Gauss hypergeometric 2F1 used by the exact R^2 moment functions
#       (expected_R2, var_R2, unbiased_R2, ss_aipe_R2, ss_aipe_reg_coef):
#       .hyperg_2F1
#   (D), (E) Inner-loop fast paths for the limits of ci_R2()
#   (F) Power of the model comparison F test of a change in R^2 and the
#       sample size search, shared by ss_power_R2() and ss_power_R2_change():
#       .R2_change_power, .R2_change_power_guarded, .R2_imprecise_message,
#       .R2_power_search_N
#   (G) The half-width search of ss_aipe_R2(): .R2_half_width_search_N
#   (H) ci_R2() as the planner ss_aipe_R2() uses it: .ci_R2_planning

# --- (C) Gauss hypergeometric 2F1 (base-R replacement for gsl::hyperg_2F1) ----
# Sums the Gauss hypergeometric series 2F1(a, b; c; x) with the term-ratio
# recurrence  t_{k+1} / t_k = (a + k)(b + k) / ((c + k)(k + 1)) * x.
#
# This replaces gsl::hyperg_2F1() so DMAR carries no GSL system-library
# dependency. DMAR only ever calls it with a = b in {1, 2}, c = (N + const)/2
# (large, positive, > a), and x in [0, 1) (the squared multiple correlation R^2,
# or 1 - R^2), where the series converges. It matches gsl to machine precision
# across that range and is in fact MORE accurate than gsl as x -> 1 (gsl loses
# precision near the boundary; the series was verified term by term against the
# independent Euler integral representation), besides being several times
# faster. max_terms is a generous ceiling: the slowest corner DMAR can reach
# (c near 1.5 with x near 1) converges in about 28,000 terms, and typical calls
# converge in a few dozen. Not exported.
.hyperg_2F1 <- function(a, b, c, x, tol = 1e-15, max_terms = 1e6L) {
  if (x == 0) {
    return(1)
  }
  term <- 1
  total <- 1
  for (k in 0:(max_terms - 1L)) {
    term <- (term*(a + k)*(b + k)/((c + k)*(k + 1)))*x
    total <- total + term
    if (abs(term) <= tol*abs(total)) {
      return(total)
    }
  }
  .dmar_warn(c(
    "'.hyperg_2F1' did not reach tolerance in ", max_terms,
    " terms; returning the last partial sum."
  ), "result_qualified")
  total
}

# --- (A) The distribution of the sample R^2 with random predictors ----------
#
# With the outcome and the p predictors jointly multivariate normal, the
# sample R^2 of N cases has the distribution function
#   P(R^2 <= r | rho^2) = sum over k >= 0 of w_k I_r(a + k, b),
# where a = p/2, b = (N - p - 1)/2, I_r is the regularized incomplete beta
# function (pbeta()), and w_k are the negative binomial probabilities
#   w_k = Gamma(m + k) / {Gamma(m) k!} (1 - rho^2)^m rho^(2k),  m = (N - 1)/2,
# of size m and success probability 1 - rho^2 (Fisher, 1928; Gurland, 1968,
# p. 280, Equations 38 and 39, with the beta form of Equation 31; Gurland's
# p counts the outcome with the predictors). At rho^2 = 0 it is the central
# beta distribution of the omnibus F test.
#
# The weights have mean mu = m theta and variance m theta (1 + theta), with
# theta = rho^2 / (1 - rho^2), so the number of terms that matter grows with
# the square root of N and without bound as rho^2 approaches 1. The series
# is summed over the k from the 1e-17 quantile of the weights to their 1 -
# 1e-17 quantile when there are fewer than .random_R2_terms_max of them (the
# probability left out is below 2e-17); otherwise the probability comes from
# the characteristic function by numerical inversion. An inversion takes
# about as long as a series of 3,000 terms; the series is used up to the
# larger number because it also gives the derivative that the search for a
# confidence limit uses, (B) below.

.random_R2_terms_max <- 5000

# P(R^2 <= R2_obs) (lower_tail = TRUE) or P(R^2 > R2_obs) (lower_tail =
# FALSE) at rho^2 = rho2, for scalar arguments with N > p + 1. With
# derivative = TRUE the result is c(probability, its derivative in rho^2);
# the derivative is NA at rho2 = 0 and where the probability comes from the
# inversion. The probability is NA only if neither the inversion nor a
# series of at most 1e6 terms can give it.
.random_R2_cdf <- function(R2_obs, rho2, N, p, lower_tail = TRUE,
                           derivative = FALSE) {
  result <- function(probability, slope = NA_real_) {
    if (derivative) c(probability, slope) else probability
  }
  if (R2_obs <= 0 || R2_obs >= 1) {
    return(result(as.numeric((R2_obs >= 1) == lower_tail), 0))
  }
  if (rho2 <= 0) {
    probability <- stats::pbeta(
      R2_obs, p/2, (N - p - 1)/2,
      lower.tail = lower_tail
    )
    return(result(probability))
  }
  if (rho2 >= 1) {
    return(result(if (lower_tail) 0 else 1))
  }
  m <- (N - 1)/2
  # The weights span about 17 standard deviations, so a window that is too
  # long is recognized before its quantiles are computed.
  if (sqrt(m*rho2)/(1 - rho2) <= .random_R2_terms_max/17) {
    window <- .random_R2_window(rho2, m)
    if (window[2L] - window[1L] < .random_R2_terms_max) {
      return(.random_R2_series(
        R2_obs, rho2, N, p, lower_tail, window,
        derivative
      ))
    }
  }
  probability <- .random_R2_inversion(R2_obs, rho2, N, p, lower_tail)
  if (is.na(probability)) {
    window <- .random_R2_window(rho2, m)
    if (window[2L] - window[1L] < 1e6) {
      probability <- .random_R2_series(
        R2_obs, rho2, N, p, lower_tail,
        window, FALSE
      )
    }
  }
  result(probability)
}

# The k from the 1e-17 quantile of the negative binomial weights to their
# 1 - 1e-17 quantile.
.random_R2_window <- function(rho2, m) {
  c(
    stats::qnbinom(1e-17, m, 1 - rho2),
    stats::qnbinom(1e-17, m, 1 - rho2, lower.tail = FALSE)
  )
}

# The series over the window k0, ..., k1. The weights follow from w_k0 by
#   w_{k+1} = w_k rho^2 (m + k) / (k + 1),
# and the beta probabilities from one of them by the recurrence of the
# incomplete beta function in its first argument,
#   I_r(a + k, b) = I_r(a + k + 1, b) + t_k, where
#   t_k = r^(a + k) (1 - r)^b / {(a + k) B(a + k, b)} and
#   t_{k+1} = t_k r (a + b + k) / (a + k + 1).
# I_r(a + k, b) falls as k rises and its complement rises, so each tail is
# accumulated from the end of the window at which it is smallest, by adding
# positive terms, which keeps its relative accuracy. The terms t_k are
# formed on the log scale when the first of them would be too small to
# represent. The derivative uses d log(w_k) / d rho^2 = (k - mu) / rho^2.
.random_R2_series <- function(R2_obs, rho2, N, p, lower_tail, window,
                              derivative) {
  a <- p/2
  b <- (N - p - 1)/2
  m <- (N - 1)/2
  k <- window[1L]:window[2L]
  n <- length(k)
  before <- k[-n]
  w <- stats::dnbinom(k[1L], m, 1 - rho2)*
    cumprod(c(1, rho2*(m + before)/(before + 1)))
  log_t <- stats::dbeta(R2_obs, a + k[1L], b, log = TRUE) + log(R2_obs) +
    log1p(-R2_obs) - log(a + k[1L])
  ratio <- R2_obs*(a + b + before)/(a + before + 1)
  t_k <- if (log_t > -700) {
    exp(log_t)*cumprod(c(1, ratio))
  } else {
    exp(log_t + cumsum(c(0, log(ratio))))
  }
  tail <- if (lower_tail) {
    stats::pbeta(R2_obs, a + k[n], b) + rev(cumsum(rev(c(t_k[-n], 0))))
  } else {
    stats::pbeta(R2_obs, a + k[1L], b, lower.tail = FALSE) +
      cumsum(c(0, t_k[-n]))
  }
  probability <- sum(w*tail)
  if (!derivative) {
    return(probability)
  }
  mu <- m*rho2/(1 - rho2)
  c(probability, sum(w*(k - mu)*tail)/rho2)
}

# The inversion. U = R^2 / (1 - R^2) has the distribution of the ratio
# Y1 / Y2 of independent variables with the characteristic functions
#   (1 - 2it)^b (1 - 2 lambda it)^(-m)  and  (1 - 2it)^(-b),
# lambda = 1 / (1 - rho^2) (Gurland, 1968, Theorem 1, p. 278). So
# P(R^2 <= r) = P(D <= 0) for D = Y1 - x Y2, x = r / (1 - r), whose
# characteristic function is
#   phi(t) = (1 - 2it)^b (1 - 2 lambda it)^(-m) (1 + 2x it)^(-b),
# and by the inversion theorem of Gil-Pelaez (1951)
#   P(D <= 0) = 1/2 - (1/pi) integral over t > 0 of Im{phi(t)} / t.
# With s = 2t = exp(u) the integrand in u is |phi| sin(arg phi), where
#   log |phi| = {b log(1 + s^2) - m log(1 + lambda^2 s^2)
#                - b log(1 + x^2 s^2)} / 2,
#   arg phi = m atan(lambda s) - b atan(s) - b atan(x s).
# Below s0 = 1e-8 / max(1, lambda, x) the integrand is s (m lambda - b - b x)
# to first order in s, and that part is added in closed form. Beyond the
# larger of 1 and 1 / x, |phi| falls as a power of s that rises to m, and the
# integral stops 5 + 50 / m further on the log scale. Between, it is taken
# in pieces about sqrt(8 / var(D)), the s at which a normal characteristic
# function with the variance of D has fallen to exp(-1).
#
# Where 0 is far in a tail of D the integrand oscillates too often to be
# integrated accurately. That tail is bounded above by the Chernoff bound,
# the smallest value of E{exp(t D)} over the t on that side of 0 at which it
# is finite, and it is taken to be 0 when the bound is below 1e-30. The
# result is NA if an integral does not converge.
.random_R2_inversion <- function(R2_obs, rho2, N, p, lower_tail) {
  b <- (N - p - 1)/2
  m <- (N - 1)/2
  x <- R2_obs/(1 - R2_obs)
  lambda <- 1/(1 - rho2)
  theta <- lambda - 1
  lower_is_far <- p + 2*m*theta - x*(N - p - 1) > 0
  log_mgf <- function(t) {
    b*log1p(-2*t) - m*log1p(-2*lambda*t) - b*log1p(2*x*t)
  }
  side <- if (lower_is_far) c(-1/(2*x), 0) else c(0, 1/(2*lambda))
  bound <- stats::optimize(log_mgf, side, tol = 1e-10*(side[2L] - side[1L]))
  if (bound[["objective"]] < log(1e-30)) {
    return(if (lower_is_far == lower_tail) 0 else 1)
  }
  integrand <- function(u) {
    s <- exp(u)
    exp(0.5*(b*log1p(s^2) - m*log1p((lambda*s)^2) - b*log1p((x*s)^2)))*
      sin(m*atan(lambda*s) - b*atan(s) - b*atan(x*s))
  }
  var_D <- 2*p + 4*m*theta*(2 + theta) + 2*x^2*(N - p - 1)
  u_0 <- log(1e-8/max(1, lambda, x))
  u_end <- log(max(1, 1/x)) + 5 + 50/m
  u_mid <- 0.5*log(8/var_D)
  cuts <- unique(sort(c(u_0, u_end, pmin(pmax(u_mid + c(-3, 3), u_0), u_end))))
  total <- exp(u_0)*(m*lambda - b - b*x)
  for (i in seq_len(length(cuts) - 1L)) {
    piece <- stats::integrate(integrand, cuts[i], cuts[i + 1L],
      subdivisions = 1000L, rel.tol = 1e-12, abs.tol = 1e-15,
      stop.on.error = FALSE
    )
    if (!identical(piece[["message"]], "OK")) {
      return(NA_real_)
    }
    total <- total + piece[["value"]]
  }
  probability <- if (lower_tail) 0.5 - total/pi else 0.5 + total/pi
  min(max(probability, 0), 1)
}

# The quantile of the sample R^2: the value below which (lower_tail = TRUE)
# or above which (FALSE) a proportion prob of its distribution lies at
# rho^2 = rho2. At rho2 = 0 it is the central beta quantile, the critical
# value of the omnibus F test, which .R2_change_power() takes from here for
# ss_power_R2() and ss_power_R2_change(). The branch for a nonzero rho2
# finds the root of the distribution function; it has no exported caller and
# is the dual of the one-sided limit of ci_R2().
.random_R2_quantile <- function(prob, rho2, N, p, lower_tail = TRUE) {
  if (rho2 <= 0) {
    return(stats::qbeta(prob, p/2, (N - p - 1)/2, lower.tail = lower_tail))
  }
  stats::uniroot(
    function(r) {
      .random_R2_cdf(r, rho2, N, p, lower_tail = lower_tail) - prob
    },
    c(0, 1),
    tol = 1e-14
  )[["root"]]
}

# --- (B) Confidence limits for rho^2 with random predictors -----------------
#
# .random_R2_limit(R2_obs, alpha, N, p, lower_tail) returns the population
# rho^2 at which P(R^2 <= R2_obs) (lower_tail = TRUE) or P(R^2 > R2_obs)
# (lower_tail = FALSE) equals alpha: the upper confidence limit with alpha =
# alpha_upper, and the lower limit with alpha = alpha_lower. The first
# probability falls and the second rises as rho^2 rises. The caller has
# checked that the root is above 0: at rho^2 = 0 the first probability is
# above alpha for the upper limit, and the second is below alpha for the
# lower limit.
#
# The root is found in v = atanh(rho), rho^2 = tanh(v)^2, on which the normal
# quantile of the probability is close to linear: Fisher's z of the sample
# R is roughly normal with mean atanh(rho) and variance 1 / (N - 3), which
# also gives the starting value. Newton steps on qnorm(probability) -
# qnorm(alpha) use the derivative of the series, or a secant where the
# probability comes from the inversion, and a step that would leave the
# bracket established so far is replaced by bisection (or, while the bracket
# has no upper end, by doubling v). The iterations stop when a step is
# smaller than 1e-12 v.
.random_R2_limit <- function(R2_obs, alpha, N, p, lower_tail) {
  direction <- if (lower_tail) -1 else 1
  target <- stats::qnorm(alpha)
  gap <- function(v) {
    rho2 <- tanh(v)^2
    tail <- .random_R2_cdf(R2_obs, rho2, N, p,
      lower_tail = lower_tail,
      derivative = TRUE
    )
    if (is.na(tail[1L])) {
      .dmar_refuse(c(
        "The distribution of the sample R2 could not be computed at a ",
        "population value of ", format(rho2, digits = 15), " with N = ", N,
        " and p = ", p, "."
      ), "computation_failed")
    }
    z <- stats::qnorm(min(max(tail[1L], 0), 1))
    c(
      direction*(z - target),
      direction*tail[2L]*2*sqrt(rho2)*(1 - rho2)/stats::dnorm(z)
    )
  }
  slope_z <- sqrt(max(N - 3, 1))
  v <- atanh(sqrt(R2_obs)) + direction*target/slope_z
  if (!(v > 0)) v <- atanh(sqrt(R2_obs))/2
  low <- 0
  high <- Inf
  v_last <- NA_real_
  gap_last <- NA_real_
  for (iteration in seq_len(200L)) {
    at_v <- gap(v)
    g <- at_v[1L]
    if (g == 0) break
    if (g < 0) low <- v else high <- v
    secant <- (g - gap_last)/(v - v_last)
    slope <- if (is.finite(at_v[2L]) && at_v[2L] > 0) {
      at_v[2L]
    } else if (is.finite(secant) && secant > 0) {
      secant
    } else {
      slope_z
    }
    step <- -g/slope
    if (is.finite(step) && abs(step) <= 1e-12*v) {
      v <- v + step
      break
    }
    v_last <- v
    gap_last <- g
    v <- v + step
    if (!is.finite(v) || v <= low || v >= high) {
      v <- if (is.finite(high)) (low + high)/2 else max(2*v_last, v_last + 1)
    }
    if (high - low <= 1e-12*v) break
  }
  tanh(v)^2
}


# --- (D) Inner-loop fast path for ci_R2 with random predictors -------------
#
# Returns just the (lower, upper) numeric vector of the R^2 CI with random
# predictors, skipping the data.frame construction and class tagging that
# ci_R2() does. Used by ss_aipe_R2
# (and other iterative sample size searches) where building thousands
# of data.frames in the inner loop dominates the runtime.
#
# Returns NA boundaries for the degenerate alpha = 0 / 1 cases (rare in
# the iterative search) so callers can detect and dispatch to ci_R2()
# for the full handling.

.ci_R2_random_limits_fast <- function(R2, N, p, alpha_lower, alpha_upper) {
  pul <- alpha_upper
  pll <- 1 - alpha_lower
  if (pul == 0 || pll == 1) {
    return(c(NA_real_, NA_real_))
  }
  # See ci_R2(): the CDF's supremum over rho^2 is at rho^2 = 0, so a target
  # probability above it has no interior solution. The lower limit is then
  # 0, and the upper limit does not exist and is NA, as in ci_R2(). (At the
  # expected sample R^2 that ss_aipe_R2() passes, the CDF at rho^2 = 0 is
  # above one half, so with tails of at most one half neither case arises
  # there.)
  C0 <- .random_R2_cdf(R2_obs = R2, rho2 = 0, N = N, p = p)
  ll <- if (C0 <= pll) {
    0
  } else {
    .random_R2_limit(R2, alpha_lower, N, p, lower_tail = FALSE)
  }
  ul <- if (C0 < pul) {
    NA_real_
  } else if (C0 == pul) {
    0
  } else {
    .random_R2_limit(R2, alpha_upper, N, p, lower_tail = TRUE)
  }
  if (!is.na(ul) && ll > ul) {
    return(c(NA_real_, NA_real_))
  }
  c(ll, ul)
}


# --- (E) Inner-loop fast path for ci_R2 with fixed predictors --------------
#
# Returns just the (lower, upper) numeric vector of the R^2 CI under
# the fixed-predictors method (inversion of the noncentral F), skipping
# the data.frame construction and class tagging that ci_R2() does.
# Used by ss_aipe_R2's fixed-predictors inner loop.
#
# The bulk of the cost in this path is the ci_nc_F root finding
# itself; this helper saves the per-iteration data.frame allocations
# that wrap the inputs and outputs to ci_nc_F.

.ci_R2_fixed_limits_fast <- function(R2, N, p, alpha_lower, alpha_upper,
                                     tol = 1e-9) {
  df_1 <- p
  df_2 <- N - p - 1
  F_val <- .convert_R2_f_fast(R2, df_1, df_2)
  Limits <- .ci_nc_F_values(
    F_value = F_val, df_1 = df_1, df_2 = df_2,
    conf_level = NULL, tol = tol,
    alpha_lower = alpha_lower,
    alpha_upper = alpha_upper
  )[["table"]]
  lower_lambda <- Limits[["value"]][Limits[["term"]] == "ci_lower"]
  upper_lambda <- Limits[["value"]][Limits[["term"]] == "ci_upper"]
  ll <- .convert_lambda_R2_fast(lower_lambda, N)
  ul <- if (is.infinite(upper_lambda)) {
    1
  } else {
    .convert_lambda_R2_fast(upper_lambda, N)
  }
  c(ll, ul)
}


# --- (F) Power and sample size for the test of a change in R^2 ---------------
#
# The model comparison F test of u = p_full - p_restricted predictors added
# to a model that has p_restricted predictors. With p_restricted = 0 it is
# the omnibus test of all p_full predictors.

# Power of the test at total sample size N.
#
# Fixed predictors: F is noncentral F with u and N - p_full - 1 degrees of
# freedom and noncentrality N f2. The numerator sum of squares is sigma^2
# times a noncentral chi square on u degrees of freedom with noncentrality
# mu'(P_full - P_restricted) mu / sigma^2, P the projection onto a model's
# columns and mu the mean vector, which is N f2 when the two R^2 values are
# those of the design itself (sums of squares over N). For one added
# predictor this is Kelley and Maxwell (2008, Equations 19, 21, and 31).
# (Equation 22 of the chapter prints the denominator of f2 as the full
# model's R^2; Equations 19, 31, and 32 and the worked example of pp. 181 to
# 182 use one minus it, as the code does.)
#
# Random predictors (multivariate normal): the sample squared multiple
# partial correlation of the outcome with the u added predictors given the
# other p_restricted has the distribution of a sample squared multiple
# correlation with u predictors and a sample size of N - p_restricted
# (Gatsonis and Sampson, 1989, p. 518). That distribution, (A) above, is
# evaluated at rho^2 = f2 / (1 + f2), the population squared multiple
# partial correlation; the critical value is the central beta quantile of
# the omnibus test, which the quantile function returns at rho2 = 0.
#
# Arguments
#   N                 : total sample size
#   f2                : Cohen's f^2 for the change, (rho^2_full -
#                       rho^2_restricted) / (1 - rho^2_full)
#   p_full            : predictors in the full model
#   p_restricted      : predictors in the restricted model (0 for none)
#   alpha_level       : Type I error rate
#   random_predictors : TRUE or FALSE
# Returns
#   The power; 0 when N leaves no error degrees of freedom.

.R2_change_power <- function(N, f2, p_full, p_restricted, alpha_level,
                             random_predictors) {
  u <- p_full - p_restricted
  df_2 <- N - p_full - 1
  if (df_2 < 1) {
    return(0)
  }
  if (random_predictors) {
    N_star <- N - p_restricted
    R2_crit <- .random_R2_quantile(alpha_level,
      rho2 = 0, N = N_star, p = u,
      lower_tail = FALSE
    )
    .random_R2_cdf(
      R2_obs = R2_crit, rho2 = f2/(1 + f2), N = N_star, p = u,
      lower_tail = FALSE
    )
  } else {
    f_crit <- .qf_exact(alpha_level, df1 = u, df2 = df_2, lower_tail = FALSE)
    1 - pf(f_crit, df1 = u, df2 = df_2, ncp = N*f2)
  }
}

# .R2_change_power() with R's two noncentral beta warnings turned into a
# missing value. The noncentral beta routine, on which pf() rests, loses
# accuracy once the noncentrality passes about one million and says so with
# one of two warnings ("full precision may not have been achieved in
# 'pnbeta'", "convergence failed in 'pnbeta'"). A power computed through
# either can be wrong by an amount that is not small, so the warnings are
# muffled here and NA is returned in place of a number; the callers refuse a
# missing power. Other warnings pass through.

.R2_change_power_guarded <- function(N, f2, p_full, p_restricted, alpha_level,
                                     random_predictors) {
  state <- new.env(parent = emptyenv())
  state$imprecise <- FALSE
  power_now <- withCallingHandlers(
    .R2_change_power(
      N, f2, p_full, p_restricted, alpha_level,
      random_predictors
    ),
    warning = function(w) {
      if (grepl("pnbeta", conditionMessage(w), fixed = TRUE)) {
        state$imprecise <- TRUE
        invokeRestart("muffleWarning")
      }
    }
  )
  if (state[["imprecise"]]) NA_real_ else power_now
}

# The reason given when .R2_change_power_guarded() returned NA at N.

.R2_imprecise_message <- function(N, f2) {
  paste0(
    "At a sample size of ",
    format(N, scientific = FALSE, big.mark = ","),
    " the noncentrality parameter of the test is about ",
    format(signif(N*f2, 3), scientific = FALSE, big.mark = ","),
    ", beyond the point (about one million) to which R computes ",
    "the noncentral F distribution accurately, so no power is ",
    "returned. This happens only at very large sample sizes."
  )
}

# .R2_power_search_N(power_at_N, N_min, desired_power, imprecise_message,
#                    N_max = 1e7)
#
# The smallest whole N >= N_min at which power_at_N(N) is no less than
# desired_power.
#
# The smallest admissible size is evaluated first, so a target the minimum
# already attains returns that minimum. Otherwise the size is doubled until
# the target is met and the smallest such size is then found by bisection on
# whole numbers; power is nondecreasing in N for these tests.
#
# A size at which the power cannot be computed accurately (NA from
# power_at_N) is treated as lying above the sizes at which it can, since the
# noncentrality grows with the size. Such a size closes the bracket from
# above without counting as having met the target; the bisection then either
# finds a size below it that meets the target, or ends with the bracket still
# closed by a size without a power, and the search stops with the reason.
#
# Arguments
#   power_at_N        : function of N returning the power, or NA
#   N_min             : smallest admissible total sample size
#   desired_power     : the target
#   imprecise_message : function of N returning the reason for an NA
#   N_max             : the search does not go beyond this size
# Returns
#   list(N = , power = ).

.R2_power_search_N <- function(power_at_N, N_min, desired_power,
                               imprecise_message, N_max = 1e7) {
  N_low <- N_min
  power_low <- power_at_N(N_low)
  if (is.na(power_low)) {
    .dmar_refuse(imprecise_message(N_low), "computation_failed")
  }
  if (power_low >= desired_power) {
    return(list(N = N_low, power = power_low))
  }
  repeat {
    if (N_low >= N_max) {
      .dmar_refuse(
        "Failed to reach 'desired_power' within a reasonable sample size.",
        "computation_failed"
      )
    }
    N_high <- min(2*N_low, N_max)
    power_high <- power_at_N(N_high)
    if (is.na(power_high) || power_high >= desired_power) break
    N_low <- N_high
  }
  # Here power at N_low is below the target and power at N_high meets it or
  # could not be computed.
  while (N_high - N_low > 1) {
    N_mid <- floor((N_low + N_high)/2)
    power_mid <- power_at_N(N_mid)
    if (is.na(power_mid) || power_mid >= desired_power) {
      N_high <- N_mid
      power_high <- power_mid
    } else {
      N_low <- N_mid
    }
  }
  if (is.na(power_high)) {
    .dmar_refuse_argument(c(
      "The sample size that attains 'desired_power' is above ",
      format(N_low, scientific = FALSE, big.mark = ","), ". ",
      imprecise_message(N_high)
    ), arg = "desired_power")
  }
  list(N = N_high, power = power_high)
}


# --- (G) The half-width search of ss_aipe_R2() -------------------------------
#
# The smallest whole N >= N_min such that the distance from the expected
# sample R^2 to one confidence limit is no larger than width at N and at
# every larger sample size: one more than the largest N at which the
# distance is larger than width, and N_min when there is no such N. A
# distance is within width when it exceeds it by no more than tol, and a
# distance that cannot be computed (NA) is not within it.
#
# The first N of an upward search at which the distance is within width is
# not that sample size in general. At a small N with several predictors the
# expected sample R^2 is far above the population value and the upper limit
# is close to that expected value or below it, so the distance to the upper
# limit is small or negative there; it rises to one maximum as N grows and
# falls from then on.
# The distance to the lower limit falls from the smallest N on, except at
# 99 percent with one predictor and a population R^2 from .70 to .90, where
# the lower limit is 0 at the smallest N and the distance, there the
# expected sample R^2 itself, rises by less than .005 over the first few N
# (at .70 after falling by .0023, the exception to (b) below).
#
# The search rests on three properties of these distances as functions of
# N. They were checked numerically and are not proved: on 1,440 profiles
# (random and fixed predictors; 12 values of the population R^2 from .02 to
# .95; 1 to 20 predictors; 90, 95, and 99 percent), at every N from 2p + 3
# to 1,200 and on a geometric grid from there to 60,000.
#
#   (a) The covering width, the largest of the full width of the interval
#       and the two distances, does not rise with N. Neither distance is
#       larger than it, so at and beyond a sample size at which it is
#       within width both distances are within width. (The full width did
#       not rise in any profile either, and the lower limit was never above
#       the expected sample R^2, so the full width bounds the distance to
#       the upper limit. It does not bound the distance to the lower limit:
#       in 450 of the profiles, 150 with random predictors, all with 10 or
#       more, and 300 with fixed predictors, all with 7 or more, the upper
#       limit is below the expected sample R^2 at some N, and there that
#       distance is larger than the full width.)
#   (b) The distance rises to at most one maximum, so the sample sizes at
#       which it is larger than width are consecutive. The exception is the
#       distance to the lower limit at 99 percent with one predictor and a
#       population R^2 of .70, which has a second maximum at N = 9, .0008
#       below the first, at N = 5: there the sample sizes that miss a width
#       are consecutive unless the width is within .0024 of the largest
#       distance.
#   (c) The limits are computed to a tolerance (a Newton step below 1e-12
#       of atanh(rho) with random predictors, (B) above, and the tol of
#       the root finding of ci_nc_F() with fixed predictors), so (b) holds
#       only up to their rounding: where the distance passes width on its
#       way down it can pass it more than once only when it is within that
#       rounding of width. Rounding also limits step (2) below: when width
#       is within the rounding of the maximum of the distance, a single
#       sample size beside the maximum can miss width by rounding while
#       every sample size the search evaluates meets it, and the search
#       then returns N_min.
#
# The steps: (1) double N from N_min until the covering width is within
# width, which bounds the answer from above by (a); (2) find a sample size
# below that bound at which the distance is larger than width, N_min itself
# when it is one, and otherwise by a ternary search for the maximum of the
# distance that stops at the first such size it meets, and return N_min
# when there is none; (3) bisect between that sample size and the bound,
# which by (b) ends one above the largest sample size that misses, up to
# the rounding of (c); (4) step upward from there until the distance has
# been within width at max(10, N / 50) consecutive sample sizes, and return
# the first of them. The search evaluates the limits at a few dozen sample
# sizes, and at about a hundred for a plan of several thousand.
#
# The search stops with an error for width when step (1) reaches N_max
# without a bound, or when step (4) reaches N_max. Neither means that no
# sample size meets width, and each message says what the search did not
# find. The bound of step (1) is about four times the sample size the
# distance needs (the full width is about twice the distance, and both
# fall as 1 / sqrt(N)), and up to twice that by the doubling. A small
# target can therefore require more than N_max even if a smaller N meets
# the requested half-width. In the fixed-predictor analysis, large
# noncentralities use a positive mixture of central beta probabilities.
#
# Arguments
#   distances_at_N : function of N returning c(the distance planned for,
#                    the covering width)
#   N_min          : smallest sample size the search considers
#   width          : the target for the distance
#   tol            : a distance above width by no more than this is within it
#   N_max          : the search does not go beyond this size, and stops
#                    with an error for width when it would have to
# Returns
#   The sample size.

.R2_half_width_search_N <- function(distances_at_N, N_min, width, tol,
                                    N_max = 1e7) {
  within <- function(x) !is.na(x) && x - width <= tol
  N_max_text <- format(N_max, scientific = FALSE, big.mark = ",")
  refuse_width <- function(what) {
    .dmar_refuse_argument(
      c(
        "'width' is ", format(width), ", and the search ", what,
        " Give a larger 'width'."
      ),
      arg = "width", value = width
    )
  }
  at_min <- distances_at_N(N_min)

  # (1) A sample size from which both distances stay within width.
  N_high <- N_min
  covering <- at_min[2L]
  while (!within(covering)) {
    if (N_high >= N_max) {
      .dmar_refuse_argument(
        c(
          "'width' is ", format(width),
          ", narrower than can be planned within ",
          "the search limits. To confirm that the distance from the ",
          "expected sample R2 to the limit stays within 'width', the search ",
          base::paste0(
            "needs the confidence limits at sample sizes several times ",
            "the plan. "
          ),
          "The required bound is above ", N_max_text,
          base::paste0(
            ", the largest sample size the search tries, or the limits ",
            "could not "
          ),
          "be evaluated at that bound. Give a larger 'width'."
        ),
        arg = "width", value = width
      )
    }
    N_high <- min(2*N_high, N_max)
    covering <- distances_at_N(N_high)[2L]
  }
  if (N_high == N_min) {
    return(N_min)
  }

  # (2) A sample size below N_high at which the distance is larger than
  # width.
  if (!within(at_min[1L])) {
    N_low <- N_min
  } else {
    N_low <- NA_real_
    left <- N_min
    right <- N_high
    while (is.na(N_low) && right - left > 2) {
      third <- (right - left) %/% 3
      N_a <- left + third
      N_b <- right - third
      d_a <- distances_at_N(N_a)[1L]
      d_b <- distances_at_N(N_b)[1L]
      if (!within(d_a)) {
        N_low <- N_a
      } else if (!within(d_b)) {
        N_low <- N_b
      } else if (d_a < d_b) {
        left <- N_a
      } else {
        right <- N_b
      }
    }
    # The bracket has closed on the maximum without meeting a distance
    # larger than width (its one interior point was N_a or N_b of the last
    # pass), so the distance is within width from N_min on.
    if (is.na(N_low)) {
      return(N_min)
    }
  }

  # (3) The distance is larger than width at N_low and within it at N_high.
  while (N_high - N_low > 1) {
    N_mid <- (N_low + N_high) %/% 2
    if (within(distances_at_N(N_mid)[1L])) N_high <- N_mid else N_low <- N_mid
  }

  # (4) N_high is within width; so must be the sample sizes after it.
  run_needed <- max(10, ceiling(N_high/50))
  run <- 1
  N <- N_high
  while (run < run_needed) {
    if (N >= N_max) {
      refuse_width(c(
        "reached ", N_max_text, ", the largest sample size it tries, before ",
        "it had confirmed that the distance from the expected sample R2 to ",
        "the limit stays within 'width'."
      ))
    }
    N <- N + 1
    if (within(distances_at_N(N)[1L])) {
      run <- run + 1
    } else {
      N_high <- N + 1
      run <- 0
    }
  }
  N_high
}


# --- (H) ci_R2() as the planner ss_aipe_R2() uses it -------------------------
#
# .ci_R2_planning(...) takes the arguments of ci_R2() and returns what it
# returns, except in one case. The assurance step of Kelley (2008) evaluates the
# width of the interval at a confidence limit of R^2 used as a planning value,
# and with a small population R^2 that limit can be 0 or close to it. With
# random predictors ci_R2() reports the upper limit there as undefined (NA, with
# a warning, when the planning value is below the alpha_upper quantile of
# its distribution at rho^2 = 0). The procedure takes the interval there as
# running from 0 to 0, of width 0, and so does this function, without the
# warning, so that the plans are those of the procedure. Every other result of
# ci_R2(), and every other warning, passes through unchanged.
.ci_R2_planning <- function(...) {
  # The handler records the case in an environment made for it, so that it
  # updates it by ordinary assignment.
  state <- new.env(parent = emptyenv())
  state$undefined <- FALSE
  r <- withCallingHandlers(
    ci_R2(...),
    warning = function(w) {
      if (grepl("population squared multiple correlation of 0 the probability",
        conditionMessage(w),
        fixed = TRUE
      )) {
        state$undefined <- TRUE
        invokeRestart("muffleWarning")
      }
    }
  )
  if (state[["undefined"]]) {
    up <- r[["term"]] == "ci_upper"
    a <- list(...)
    alpha_upper <- if (!is.null(a[["alpha_upper"]])) {
      a[["alpha_upper"]]
    } else {
      (1 - (if (is.null(a[["conf_level"]])) 0.95 else a[["conf_level"]]))/2
    }
    r[["value"]][up] <- 0
    r[["prob_less"]][up] <- 1 - alpha_upper
    r[["prob_greater"]][up] <- alpha_upper
  }
  r
}

# Equal off-diagonal predictor correlations give eigenvalues 1 - r
# and 1 + (p - 1)r. Both must be positive before solving the model.
.check_R2_sim_covariance <- function(p, true_cor_YX, true_cor_XX) {
  if (!is.numeric(true_cor_YX) || length(true_cor_YX) != 1L ||
        !is.finite(true_cor_YX) || true_cor_YX == 0) {
    .dmar_refuse_argument(c(
      "'true_cor_YX' must be a finite nonzero starting covariance ",
      "for a positive population R-squared. Give the covariance of Y ",
      "with each predictor before the outcome variance is scaled."
    ), arg = "true_cor_YX", value = true_cor_YX)
  }
  if (p > 1L && (!is.numeric(true_cor_XX) || length(true_cor_XX) != 1L ||
                   !is.finite(true_cor_XX) || true_cor_XX <= (-1)/(p - 1L) ||
                   true_cor_XX >= 1)) {
    .dmar_refuse_argument(c(
      "'true_cor_XX' must lie strictly between ", format((-1)/(p - 1L)),
      " and 1 for the ", as.character(p), "-predictor covariance ",
      "matrix to be positive definite."
    ), arg = "true_cor_XX", value = true_cor_XX)
  }
  invisible(NULL)
}

# Dividing the centered cross-product by N gives the covariance of a fixed
# population design. mvrnorm's empirical option uses the sample divisor N - 1.
.fixed_R2_predictors <- function(N, population_mean, covariance) {
  draw <- MASS::mvrnorm(N, population_mean, covariance, empirical = TRUE)
  draw[, -1L, drop = FALSE]*sqrt(N/(N - 1L))
}
