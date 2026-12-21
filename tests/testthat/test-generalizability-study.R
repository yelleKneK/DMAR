test_that("balanced G components match orthogonal ANOVA and D study formulas", {
  set.seed(240)
  n <- c(24, 12, 7)
  d <- expand.grid(p = factor(1:n[1]), i = factor(1:n[2]), r = factor(1:n[3]))
  y <- rnorm(nrow(d))
  for (s in list("p", "i", "r", c("p", "i"), c("p", "r"), c("i", "r"))) {
    cells <- interaction(d[s], drop = TRUE)
    y <- y + rnorm(nlevels(cells), sd = 2)[as.integer(cells)]
  }
  ref <- anova(lm(y ~ (p + i + r)^2, d))
  g <- suppressWarnings(generalizability_study(array(y, n), c(12, 24), c(7, 7)))
  expect_equal(g$strata$mean_square, ref[["Mean Sq"]], tolerance = 1e-9)
  ms <- g$strata$mean_square
  expect_equal(g$components$estimate[1], (ms[1] - ms[4] - ms[5] + ms[7])/(
                                                                          12*7))
  v <- g$components$estimate
  er <- v[4]/12 + v[5]/7 + v[7]/84
  expect_equal(g$decisions$error[1], er)
  expect_equal(g$decisions$coefficient[1], v[1]/(v[1] + er))
  expect_equal(g$decisions$coefficient[2], v[1]/(v[1] + er + v[2]/12 + v[
    3
  ]/7 + v[6]/84))
  expect_true(all(g$decisions$ci_lower <= g$decisions$coefficient))
  expect_true(all(g$decisions$ci_upper >= g$decisions$coefficient))
})
