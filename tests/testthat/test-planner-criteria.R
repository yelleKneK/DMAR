test_that(
  base::paste0(
    "power targets are attained at the planned size and missed one ",
    "feasible size earlier"
  ),
  {
    # Cell and group counts move in whole units. One-way ANOVA, which
    # reports the total for a balanced design, moves in groups of three.
    value <- function(result, term) {
      i <- which(read_test_field(result, "term") == term)
      expect_length(i, 1L)
      read_test_field(result, "value")[[i]]
    }
    check <- function(fun, args, n_term, specified, power_term = "actual_power",
                      step = 1L) {
      target <- 0.8
      planned <- do.call(fun, c(args, list(desired_power = target)))
      n <- value(planned, n_term)
      at <- function(n) {
        req <- args
        req[[specified]] <- n
        value(do.call(fun, req), power_term)
      }
      expect_gte(at(n), target)
      expect_lt(at(n - step), target)
    }
    contrast <- list(c_weights = c(1, -1), true_contrast = 0.6, true_sd = 1)
    check(
      ss_power_c, contrast, "necessary_n_per_group",
      "specified_n_per_group"
    )
    check(
      ss_power_sc, list(c_weights = c(1, -1), true_std_contrast = 0.6),
      "necessary_n_per_group", "specified_n_per_group"
    )
    check(
      ss_power_c_ancova, c(contrast, list(true_cor = 0.5)),
      "necessary_n_per_group", "specified_n_per_group"
    )
    check(ss_power_one_way_anova, list(a = 3L, true_f = 0.25),
      "necessary_N", "specified_N",
      step = 3L
    )
    check(
      ss_power_rc, list(true_R2_Y_X = 0.5, true_R2_Y_X_without_j = 0.4, p = 5L),
      "necessary_N", "specified_N"
    )
    factors <- list(
      factor_levels = c(2L, 3L), effect_indices = 1L,
      true_f = 0.2
    )
    covariates <- list(true_covariate_R2 = 0.25, n_covariates = 2L)
    check(
      ss_power_factorial_anova, factors, "necessary_n_per_cell",
      "specified_n_per_cell"
    )
    check(
      ss_power_factorial_ancova, c(factors, covariates),
      "necessary_n_per_cell", "specified_n_per_cell"
    )
    composite <- list(
      factor_levels = c(2L, 3L),
      effects = list(
        list(factors = 1L, true_f = 0.2),
        list(factors = 2L, true_f = 0.26)
      )
    )
    check(
      ss_power_composite_anova, composite,
      "necessary_n_per_cell", "specified_n_per_cell", "composite_power"
    )
    check(
      ss_power_composite_factorial_anova, composite,
      "necessary_n_per_cell", "specified_n_per_cell", "composite_power"
    )
    check(
      ss_power_composite_factorial_ancova, c(composite, covariates),
      "necessary_n_per_cell", "specified_n_per_cell", "composite_power"
    )

    check(
      ss_power_composite_ancova, c(composite, covariates),
      "necessary_n_per_cell", "specified_n_per_cell", "composite_power"
    )
    heterogeneous <- list(
      factor_levels = 2L, true_means = c(-0.25, 0.25), true_cor = c(
        -0.45,
        0.45
      ),
      true_sd = 1, effects = list(
        list(type = "mean", factors = 1L),
        list(type = "slope", factors = 1L)
      )
    )
    check(
      ss_power_composite_factorial_ancova_het, heterogeneous,
      "necessary_n_per_cell", "specified_n_per_cell", "composite_power"
    )
    change <- list(
      true_std_reg_coef = -0.4, true_var_trend = 0.003,
      true_var_error = 0.0262, frequency = 1, duration = 4
    )
    check(
      ss_power_pcm, change, "necessary_n_per_group",
      "specified_n_per_group"
    )

    # MacCallum, Browne, and Sugawara's misspecified null fixes the critical
    # chi-square at the null noncentrality for the same sample size.
    sem <- ss_power_sem(
      null_rmsea = 0.05, true_rmsea = 0.1, df = 20L,
      desired_power = 0.8
    )
    n <- value(sem, "necessary_N")
    sem_power <- function(n) {
      critical <- stats::qchisq(0.95, 20L, ncp = (n - 1)*20*(0.05^2))
      stats::pchisq(critical, 20L, ncp = (n - 1)*20*(0.1^2), lower.tail = FALSE)
    }
    expect_gte(sem_power(n), 0.8)
    expect_lt(sem_power(n - 1L), 0.8)
  }
)

test_that(
  "the Cliff delta width is attained by the smallest feasible smaller group",
  {
    # Feng and Cliff (2004), Equation 6, bounds sampling variance by
    # (1 - delta^2) / min(n1, n2). A full width includes two half-widths.
    target <- 0.25
    for (ratio in c(0.5, 1, 2)) {
      fit <- ss_aipe_cliff_delta(
        true_delta = 0.3, width = target,
        ratio = ratio
      )
      counts <- fit$value[fit$term %in% c("n_1", "n_2")]
      expect_length(counts, 2L)
      width <- function(n) 2*stats::qnorm(0.975)*sqrt((1 - 0.3^2)/n)
      expect_lte(width(min(counts)), target)
      expect_gt(width(min(counts) - 1L), target)
    }
  }
)


test_that(
  "the omega-squared planner reaches the target width on the public F interval",
  {
    effect <- 0.1
    df_effect <- 2
    target <- 0.15
    result <- ss_aipe_omega_squared(effect, df_effect, target)
    n <- result$value[result$term == "necessary_N"]
    width <- function(n) {
      f <- 1 + effect*n/(df_effect*(1 - effect))
      ci <- ci_omega_squared(
        F_value = f, df_effect = df_effect,
        df_error = n - df_effect - 1, N = n,
        estimand = "partial", conf_level = 0.95
      )
      ci[["omega_squared_partial_ci_upper"]] - ci[[
        "omega_squared_partial_ci_lower"
      ]]
    }
    expect_lte(width(n), target)
    expect_gt(width(n - 1L), target)
  }
)

test_that(
  base::paste0(
    "joint cluster designs attain the best feasible width or cost on an ",
    "integer grid"
  ),
  {
    # A cluster mean has variance tau^2 + sigma^2/m. Independent treated
    # and control cluster means give the two terms of the variance below.
    # Enumerate every cost up to 700, including all designs that could improve
    # on either returned plan. Two clusters per arm are needed for a design.
    limit <- 700L
    designs <- expand.grid(k = 4L:(limit %/% 12L), m = 2L:(limit %/% 4L - 10L))
    treated <- round(designs$k/2)
    designs$cost <- designs$k*(10 + designs$m)
    designs$width <- 2*stats::qt(0.975, designs$k - 2L)*
      sqrt((0.1 + 0.9/designs$m)*(1/treated + 1/(designs$k - treated)))
    designs <- designs[designs$cost <= limit, ]
    common <- list(
      cluster_cost = 10, individual_cost = 1, pr_treat = 0.5,
      true_var_between = 0.1, true_var_within = 0.9
    )
    value <- function(x, name) {
      read_test_field(x, "value")[match(
        name,
        read_test_field(x, "term")
      )]
    }
    check_design <- function(plan) {
      row <- designs[["k"]] == value(plan, "necessary_n_clusters") &
        designs[["m"]] == value(plan, "necessary_cluster_size")
      expect_equal(sum(row), 1L)
      expect_close(value(plan, "budget"), designs[["cost"]][row])
      expect_close(value(plan, "expected_width"), designs[["width"]][row])
    }
    funds <- 480L
    budget <- do.call(ss_aipe_crd_both_fixed_budget, c(common, list(
      budget = funds
    )))
    check_design(budget)
    expect_close(value(budget, "expected_width"), min(designs$width[
      designs$cost <= funds
    ]))
    target <- 0.65
    width <- do.call(ss_aipe_crd_both_fixed_width, c(common, list(
      width =
        target
    )))
    check_design(width)
    expect_lte(value(width, "expected_width"), target)
    expect_close(value(width, "budget"), min(designs$cost[designs$width <=
                                                            target]))
  }
)

test_that(
  "standardized mean and RMSEA plans cross their independently inverted widths",
  {
    target <- 0.45
    effect <- 0.5
    plan <- ss_aipe_sm(true_sm = effect, width = target)
    n <- plan$value[plan$term == "necessary_N"]
    mean_width <- function(n) {
      t <- effect*sqrt(n)
      ncp <- function(p) {
        stats::uniroot(
          function(lambda) .oracle_nct(t, n - 1L, ncp = lambda) - p,
          c(t - 7, t + 7),
          tol = 1e-11
        )[["root"]]
      }
      (ncp(0.025) - ncp(0.975))/sqrt(n)
    }
    expect_lte(mean_width(n), target)
    expect_gt(mean_width(n - 1L), target)

    df <- 20L
    effect <- 0.10
    target <- 0.06
    plan <- ss_aipe_rmsea(true_rmsea = effect, df = df, width = target)
    n <- plan$value[plan$term == "necessary_N"]
    rmsea_width <- function(n) {
      denominator <- (n - 1L)*df
      statistic <- df + (effect^2)*denominator
      ncp <- function(p) {
        stats::uniroot(
          function(lambda) stats::pchisq(statistic, df, ncp = lambda) - p,
          c(0, statistic + 150),
          tol = 1e-10
        )[["root"]]
      }
      (sqrt(ncp(0.05)) - sqrt(ncp(0.95)))/sqrt(denominator)
    }
    expect_lte(rmsea_width(n), target)
    expect_gt(rmsea_width(n - 1L), target)
  }
)

test_that(
  base::paste0(
    "growth, mixed-effects and split-plot designs reach their criteria at ",
    "the first count"
  ),
  {
    target_width <- 0.05
    time <- 0:4
    variance <- 0.003 + 0.0262/sum((time - mean(time))^2)
    plan <- ss_aipe_pcm(
      true_var_trend = 0.003, true_var_error = 0.0262,
      duration = 4, frequency = 1, width = target_width
    )
    count <- plan$value[plan$term == "necessary_n_per_group"]
    slope_width <- function(n) 2*stats::qt(0.975, 2*n - 2)*sqrt(2*variance/n)
    expect_lte(slope_width(count), target_width)
    expect_gt(slope_width(count - 1L), target_width)

    target_power <- 0.8
    cluster_plan <- ss_power_mixed_effects(
      true_smd = 0.4, cluster_size = 18L,
      true_icc = 0.1, desired_power = target_power
    )
    count <- cluster_plan$value[cluster_plan$term ==
                                  "necessary_n_clusters_per_arm"]
    cluster_power <- function(k) {
      cluster_mean_var <- 0.1 + 0.9/18
      ncp <- 0.4/sqrt(2*cluster_mean_var/k)
      df <- 2*k - 2
      crit <- stats::qt(0.975, df)
      .oracle_nct(-crit, df, ncp) + .oracle_nct(crit, df, ncp,
        lower_tail = FALSE
      )
    }
    expect_gte(cluster_power(count), target_power)
    expect_lt(cluster_power(count - 1L), target_power)

    # Three groups measured four times, with compound symmetry and a
    # Greenhouse–Geisser epsilon of .8 for both repeated-measures tests.
    a <- 3L
    b <- 4L
    for (effect in c("between", "within", "interaction")) {
      plan <- ss_power_split_plot_anova(
        a = a, b = b, effect = effect, true_f = 0.2,
        true_cor = 0.3, true_epsilon = 0.8, desired_power = target_power
      )
      n <- plan$value[plan$term == "necessary_n_per_group"]
      split_power <- function(n) {
        total <- a*n
        df1 <- switch(effect,
          between = a - 1,
          within = (b - 1)*0.8,
          interaction = (a - 1)*(b - 1)*0.8
        )
        df2 <- (total - a)*if (effect == "between") 1 else (b - 1)*0.8
        variance <- if (effect == "between") 1 + (b - 1)*0.3 else (1 - 0.3)/0.8
        noncentrality <- total*b*(0.2^2)/variance
        stats::pf(stats::qf(0.95, df1, df2), df1, df2,
          ncp = noncentrality,
          lower.tail = FALSE
        )
      }
      expect_gte(split_power(n), target_power)
      expect_lt(split_power(n - 1L), target_power)
    }
  }
)
