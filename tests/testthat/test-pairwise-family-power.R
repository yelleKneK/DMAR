test_that("four-group family agrees with Table 5.21 and marginal t power", {
  a <- ss_power_pairwise_family(c(54, 54, 46, 46), 10, "complete",
    method = "quadrature", specified_n_per_group = 30
  )
  values <- setNames(a$value, a$term)
  # The companion's 400 by 320 equiprobable-grid integral has residual
  # numerical error up to 1.4e-5 versus smooth Gauss-Legendre integration.
  at <- c("complete", "minimal", "proportional", "true_familywise_error")
  printed <- c(0.365506, 0.940512, 0.688035, 0.020545)
  expect_lt(max(abs(values[at] - printed)), 2e-5)
  cutoff <- qtukey(0.95, 4, 116)/sqrt(2)
  marginal <- 1 - diff(pt(c(-cutoff, cutoff), 116, ncp = 8/sqrt(200/30)))
  expect_equal(unname(values["proportional"]), marginal, tolerance = 1e-12)
  for (criterion in at[1:3]) {
    out <- ss_power_pairwise_family(c(54, 54, 46, 46), 10, criterion,
      method = "quadrature", desired_power = 0.6
    )
    n <- out$value[1]
    prev <- ss_power_pairwise_family(c(54, 54, 46, 46), 10, criterion,
      method = "quadrature",
      specified_n_per_group = n - 1
    )
    expect_gte(generics::tidy(out)$power, 0.6)
    expect_lt(generics::tidy(prev)$power, 0.6)
  }
  sim <- ss_power_pairwise_family(c(54, 54, 46, 46), 10, "complete",
    G = 15000, seed = 571, specified_n_per_group = 30
  )
  draws <- setNames(sim$value, sim$term)
  expect_true(all(abs(draws[at] - values[at]) < 4*draws[paste0(at, "_mc_se")]))
})

test_that(
  "general family simulation respects the common error and allocation",
  {
    set.seed(937)
    state <- .Random.seed
    a <- ss_power_pairwise_family(c(1, 0, 0.2), 0.8, "minimal",
      G = 400,
      seed = 123, desired_power = 0.75
    )
    expect_identical(.Random.seed, state)
    n <- a$value[1]
    at <- function(n) {
      ss_power_pairwise_family(c(1, 0, 0.2), 0.8, "minimal",
        G = 400,
        seed = 123,
        specified_n_per_group = n
      )
    }
    expect_equal(generics::tidy(at(n))$power, generics::tidy(a)$power)
    expect_lt(generics::tidy(at(n - 1))$power, 0.75)
    expect_equal(a$value[a$term == "true_familywise_error"], 0)
    expect_error(
      ss_power_pairwise_family(c(1, 0, 0.2), 0.8, "minimal",
        method = "quadrature"
      ),
      class = "dmar_argument_invalid"
    )
    for (method in c("tukey", "bonferroni", "scheffe", "none")) {
      r <- ss_power_pairwise_family(c(0, 1), 1, "complete",
        procedure = method,
        method = "quadrature", specified_n_per_group = 10
      )
      p <- stats::power.t.test(
        n = 10, delta = 1, type = "two.sample",
        strict = TRUE
      )
      expect_equal(generics::tidy(r)$power, p$power, tolerance = 1e-7)
    }
  }
)
