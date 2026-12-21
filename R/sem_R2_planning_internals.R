# Simulate normal sufficient statistics. A future sample's ML covariance is
# Wishart(Sigma, N - 1)/N, independent of its mean N(mu, Sigma/N).
.sem_R2_plan_setup <- function(fit, outcome = NULL, population_fit = fit) {
  analysis <- .sem_R2_fit_spec(fit, outcome)
  population <- if (identical(fit, population_fit)) {
    analysis
  } else {
    .sem_R2_fit_spec(population_fit, analysis$outcome)
  }
  observed <- lavaan::lavNames(fit, "ov")
  if (!setequal(observed, lavaan::lavNames(population_fit, "ov")) ||
    !setequal(
      analysis$pt$rhs[analysis$slopes],
      population$pt$rhs[population$slopes]
    )) {
    .dmar_refuse_argument(
      paste0("Analysis and generating models must have the same observed ",
             "variables and target latent predictors."),
      arg = "population_fit"
    )
  }
  for (model in list(fit, population_fit)) {
    if (length(.sem_aux_names(model)) ||
          (isTRUE(lavaan::lavInspect(model, "options")$fixed.x) &&
             length(lavaan::lavNames(model, "ov.x")))) {
      .dmar_refuse_argument(
        paste0("Complete-data planning requires joint random variables ",
               "without fixed observed predictors or auxiliary variables."),
        arg = "fit"
      )
    }
  }
  # Check that the joint null model can be identified before starting a grid.
  profile <- .sem_R2_profile(
    fit, analysis$pt, analysis$opts,
    analysis$outcome, analysis$slopes
  )
  profile(0)
  sigma <- lavaan::lavInspect(population_fit, "cov.ov")[
    observed, observed, drop = FALSE
  ]
  root <- tryCatch(chol(sigma), error = function(e) NULL)
  if (is.null(root) || any(!is.finite(root))) {
    .dmar_refuse_argument(
      "The generating covariance matrix must be positive definite.",
      arg = "population_fit"
    )
  }
  mu <- numeric(length(observed))
  if (isTRUE(population$opts$meanstructure)) {
    mu <- as.numeric(lavaan::lavInspect(population_fit, "mean.ov")[observed])
  }
  names(mu) <- observed
  opts <- analysis$opts
  opts$se <- "none"
  opts$test <- "none"
  opts$baseline <- FALSE
  opts$missing <- "listwise"
  opts$sample.cov.rescale <- FALSE
  list(
    pt = analysis$pt, opts = opts, outcome = analysis$outcome,
    sigma = sigma, root = root, mu = mu, true_R2 = population$r2
  )
}

.sem_R2_plan_refit <- function(setup, N) {
  cov <- stats::rWishart(1L, N - 1L, setup$sigma)[, , 1L]/N
  dimnames(cov) <- dimnames(setup$sigma)
  mu <- NULL
  if (isTRUE(setup$opts$meanstructure)) {
    mu <- setup$mu + drop(stats::rnorm(length(setup$mu)) %*% setup$root)/sqrt(N)
  }
  lavaan::lavaan(
    model = setup$pt, sample.cov = cov, sample.mean = mu,
    sample.nobs = N, slot_options = setup$opts
  )
}

# Record each successful stage before attempting the next one. A failed
# endpoint cannot erase an available joint test or an admissible estimate.
.sem_R2_plan_trial <- function(setup, N, intervals, conf_level) {
  out <- data.frame(
    estimate = NA_real_, p_value = NA_real_, lower = NA_real_,
    upper = NA_real_, status = "fit_failed"
  )
  fit <- tryCatch(suppressWarnings(.sem_R2_plan_refit(setup, N)),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(out)
  }
  spec <- tryCatch(suppressWarnings(.sem_R2_fit_spec(fit, setup$outcome)),
    error = function(e) NULL
  )
  if (is.null(spec)) {
    return(out)
  }
  out$estimate <- spec$r2
  profile <- tryCatch(
    .sem_R2_profile(fit, spec$pt, spec$opts, spec$outcome, spec$slopes),
    error = function(e) NULL
  )
  out$status <- "test_failed"
  if (is.null(profile)) {
    return(out)
  }
  zero <- tryCatch(.sem_R2_zero_result(spec, profile), error = function(e) NULL)
  if (is.null(zero)) {
    return(out)
  }
  out$p_value <- zero$p_value
  out$status <- "test_only"
  if (!intervals) {
    return(out)
  }
  ci <- tryCatch(.sem_R2_fit_interval(fit, spec, zero, profile, conf_level),
    error = function(e) NULL
  )
  out$status <- "endpoint_failed"
  if (is.null(ci)) {
    return(out)
  }
  out$lower <- ci$ci_lower
  out$upper <- ci$ci_upper
  out$status <- ci$interval_status
  out
}

.sem_R2_plan_at_N <- function(setup, specified_N, G, conf_level, alpha_level,
                              width = NULL, intervals = TRUE) {
  N <- .dmar_check_count(specified_N, "specified_N",
                         min = ncol(setup$sigma) + 1L)
  G <- .dmar_check_count(G, "G", min = 2L)
  draws <- do.call(rbind, lapply(seq_len(G), function(i) {
    .sem_R2_plan_trial(setup, N, intervals, conf_level)
  }))
  mean_or_na <- function(x) if (length(x)) mean(x) else NA_real_
  mcse <- function(p, n) if (n) sqrt(p*(1 - p)/n) else NA_real_
  trials <- if (intervals) G else NA_integer_
  estimates <- draws$estimate[is.finite(draws$estimate)]
  rejected <- sum(draws$p_value < alpha_level, na.rm = TRUE)
  available <- is.finite(draws$lower) & is.finite(draws$upper)
  lo <- draws$lower[available]
  hi <- draws$upper[available]
  lengths <- hi - lo
  cover <- lo <= setup$true_R2 & hi >= setup$true_R2
  n_ci <- if (intervals) length(lo) else NA_integer_
  covered <- if (intervals) sum(cover) else NA_integer_
  narrow <- if (!is.null(width) && intervals) lengths <= width
  attained <- if (!is.null(narrow)) sum(narrow) else NA_integer_
  joint <- if (!is.null(narrow)) sum(cover & narrow) else NA_integer_
  coverage <- if (length(lo)) mean(cover) else NA_real_
  # These intervals describe Monte Carlo uncertainty in design probabilities.
  # They remain informative when every replicate succeeds or every one fails.
  probability_limits <- function(count, n) {
    if (is.na(count) || is.na(n) || n == 0L) {
      return(c(NA_real_, NA_real_))
    }
    unname(stats::binom.test(count, n, conf.level = 0.95)$conf.int)
  }
  power_ci <- probability_limits(rejected, G)
  width_ci <- probability_limits(attained, trials)
  coverage_ci <- probability_limits(covered, n_ci)
  mean_est <- mean_or_na(estimates)
  data.frame(
    specified_N = N, true_R2 = setup$true_R2, attempted = G,
    estimates_returned = length(estimates),
    tests_returned = sum(is.finite(draws$p_value)),
    rejected = rejected, power = rejected/G, power_mcse = mcse(rejected/G, G),
    power_mc_lower = power_ci[1L], power_mc_upper = power_ci[2L],
    mean_estimate = mean_est, bias = mean_est - setup$true_R2,
    intervals_returned = n_ci,
    endpoint_failed = if (intervals) {
      sum(draws$status == "endpoint_failed")
    } else {
      NA_integer_
    },
    interval_availability = n_ci/trials, mean_ci_lower = mean_or_na(lo),
    mean_ci_upper = mean_or_na(hi), mean_width = mean_or_na(lengths),
    mean_width_mcse = if (length(lo) >= 2L) {
      stats::sd(lengths)/sqrt(n_ci)
    } else {
      NA_real_
    },
    covered = covered, coverage_all = covered/trials,
    coverage_all_mcse = mcse(covered/trials, G),
    coverage_conditional = coverage,
    coverage_conditional_mcse = mcse(coverage, length(lo)),
    coverage_conditional_mc_lower = coverage_ci[1L],
    coverage_conditional_mc_upper = coverage_ci[2L],
    width_attained = attained, width_assurance = attained/trials,
    width_assurance_mcse = mcse(attained/trials, G),
    width_assurance_mc_lower = width_ci[1L],
    width_assurance_mc_upper = width_ci[2L],
    covered_and_narrow = joint, covered_and_narrow_rate = joint/trials
  )
}
