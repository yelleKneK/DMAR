test_that(
  "the standardized chapter contrast retains its positional sum of squares",
  {
    named <- ci_sc_ancova(
      adj_means = c(7.54, 11.98, 13.98), s_anova = 6.294, s_ancova = 5.393,
      c_weights = c(-1, 0, 1), n_per_group = 10, cov_means = c(17, 17.7, 17.4),
      SS_within_X = 752.5, standardizer = "s_anova"
    )
    positional <- ci_sc_ancova(
      NULL, c(7.54, 11.98, 13.98), 6.294, 5.393, "s_anova", c(-1, 0, 1),
      10, c(17, 17.7, 17.4), 752.5
    )
    expect_identical(positional[["value"]], named[["value"]])
    expect_equal(round(named[["value"]], 3), c(0.214, 1.023, 1.815))
    expect_error(ci_sc_ancova(SSwithin_x = stop("forced")), "unused argument")
    expect_error(
      ci_sc_ancova(SS_within_X = 752.5, SSwithin_x = 753), "unused argument"
    )
  }
)
