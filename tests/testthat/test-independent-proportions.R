test_that(
  "independent-group effects reproduce score and conditional references",
  {
    m <- rbind(c(12, 48), c(22, 38))
    get <- function(x) unname(x$value[1:3])
    # Newcombe method 10 and Koopman score endpoints, independently reproduced
    # by DescTools BinomDiffCI(method="score") and
    # BinomRatioCI(method="koopman").
    expect_equal(get(risk_difference(m)),
      c(-0.31726687993, -1/6, -0.00516758257),
      tolerance = 1e-8
    )
    expect_equal(get(risk_ratio(m)),
      c(0.2967300933517, 6/11, 0.9812221811136),
      tolerance = 1e-11
    )
    oi <- stats::fisher.test(m)$conf.int
    expect_equal(get(odds_ratio(m)), c(oi[1], (12*38)/(48*22), oi[2]))
    expect_equal(get(risk_difference(m)), get(risk_difference(
      successes = c(12, 22), n_per_group = c(60, 60)
    )))
    expect_equal(get(risk_difference(m[2:1, ])), -rev(get(risk_difference(m))))
    expect_equal(get(risk_ratio(m[2:1, ])), 1/rev(get(risk_ratio(m))))
    expect_equal(get(odds_ratio(m[2:1, ])), 1/rev(get(odds_ratio(m))),
      tolerance = 0.0001
    )
  }
)

test_that("score limits retain the boundary outcomes in both directions", {
  for (n1 in c(1, 4, 8)) for (n2 in c(1, 3, 7)) {
    for (x1 in unique(c(0, floor(n1/2), n1))) {
      for (x2 in unique(c(0, floor(n2/2), n2))) {
        m <- cbind(c(x1, x2), c(n1 - x1, n2 - x2))
        rr <- risk_ratio(m)$value[1:3]
        if (x1 == 0 && x2 == 0) {
          expect_equal(rr, c(0, NA_real_, Inf))
        } else {
          expect_true(rr[1] <= rr[2] && rr[2] <= rr[3])
          rev_rr <- risk_ratio(m[2:1, ])$value[1:3]
          expect_equal(rr, 1/rev(rev_rr), tolerance = 1e-9)
        }
        rd <- risk_difference(m)$value[1:3]
        expect_true(all(rd >= -1 & rd <= 1) && all(diff(rd) >= 0))
      }
    }
  }
  expect_equal(
    odds_ratio(rbind(c(2, 0), c(9, 0)))$value[1:3],
    c(0, NA_real_, Inf)
  )
  expect_error(risk_ratio(matrix(1:6, 2)), class = "dmar_argument_invalid")
  expect_error(risk_difference(successes = c(4, 1), n_per_group = c(3, 3)),
    class = "dmar_argument_invalid"
  )
  expect_error(risk_ratio(matrix(2, 2, 2), successes = c(2, 2)),
    class = "dmar_argument_invalid"
  )
  expect_error(odds_ratio(matrix(0.5, 2, 2)), class = "dmar_argument_invalid")
})

test_that("signed NNT sets preserve both infinities and endpoint directions", {
  get <- function(x) {
    unname(as.matrix(as.data.frame(x)[c(
      "ci_lower",
      "ci_upper"
    )]))
  }
  expect_equal(
    get(nnt_from_risk_difference(0.1, -0.05, 0.25)),
    matrix(c(-Inf, 4, -20, Inf), nrow = 2)
  )
  expect_equal(
    get(nnt_from_risk_difference(0.1, 0, 0.25)), matrix(c(4, Inf), 1)
  )
  expect_equal(
    get(nnt_from_risk_difference(-0.1, -0.25, 0)),
    matrix(c(-Inf, -4), 1)
  )
  expect_equal(
    get(nnt_from_risk_difference(0.2, 0.1, 0.25)), matrix(c(4, 10), 1)
  )
  expect_equal(nnt_from_risk_difference(0)$nnt, Inf)
  expect_equal(nnt_from_risk_difference(-0.25)$nnt, -4)
  expect_error(nnt_from_risk_difference(0.2, 0.1),
    class = "dmar_argument_invalid"
  )
})

test_that("independent equivalence compares the analysis interval strictly", {
  # Equality at an observed limit fails a strict comparison.
  m <- rbind(c(12, 48), c(22, 38))
  ci <- risk_difference(m, conf_level = 0.9)$value[1:3]
  q <- equivalence_proportion(
    m, prop_diff_lower = -ci[1], prop_diff_upper = 0.2
  )
  expect_equal(q$value[1:3], ci)
  expect_equal(q$value[match(
    c("equivalent", "noninferior", "nonsuperior"),
    q$term
  )], c(0, 0, 1))
  lower_only <- equivalence_proportion(m, prop_diff_lower = 0.45)
  expect_equal(lower_only$value[lower_only$term == "noninferior"], 1)
  expect_true(all(is.na(lower_only$value[
    lower_only$term %in% c("prop_diff_upper", "equivalent", "superior",
                           "nonsuperior")
  ])))
  symmetric <- equivalence_proportion(m, prop_diff_upper = 0.45)
  expect_equal(symmetric$value[symmetric$term == "equivalent"], 1)
})
