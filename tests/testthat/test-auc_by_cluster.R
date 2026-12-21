test_that("within-cluster rankings and paired differences use common cases", {
  cluster <- factor(c("z", "a", "z", "z", "a", "a", "z", "a", "z", "a"),
    levels = c("a", "z", "unused")
  )
  e <- c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, TRUE, FALSE)
  a <- c(3, 4, 2, 2, 5, 1, 1, 1, NA, 9)
  b <- c(2, 1, 1, 1, 3, 0, 3, 2, 8, NA)
  fit <- auc_by_cluster(a, e, cluster, score_2 = b)
  expect_s3_class(fit, "dmar_tbl")
  expect_identical(as.character(fit$cluster), c("z", "a"))
  expect_identical(fit$n_missing, c(1L, 1L))
  expect_identical(fit$n_event, c(2L, 2L))
  expect_identical(fit$n_nonevent, c(2L, 2L))
  expect_true(all(fit$included))
  direct <- function(x, g) {
    ok <- !is.na(a) & !is.na(b) & cluster == g
    dif <- outer(x[ok & e], x[ok & !e], "-")
    mean((dif > 0) + (dif == 0)/2)
  }
  aa <- vapply(c("z", "a"), direct, numeric(1), x = a, USE.NAMES = FALSE)
  bb <- vapply(c("z", "a"), direct, numeric(1), x = b, USE.NAMES = FALSE)
  expect_identical(fit$auc, aa)
  expect_identical(fit$auc_2, bb)
  expect_identical(fit$difference, aa - bb)
  lower <- auc_by_cluster(a, e, cluster, score_2 = b, higher = FALSE)
  expect_equal(lower$auc, 1 - aa)
  expect_equal(lower$difference, bb - aa)
  expect_identical(
    auc_by_cluster(b, e, cluster, score_2 = a)$difference,
    bb - aa
  )
})

test_that("cluster eligibility and omissions are accounted for explicitly", {
  g <- c("x", "x", "good", "good", "good", "good", "y", "z", "z", "u", NA)
  e <- c(FALSE, NA, FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, NA, TRUE)
  x <- c(1, 2, 4, 4, 4, 4, 3, 7, 2, NA, 10)
  fit <- auc_by_cluster(x, e, g)
  expect_identical(fit$included, c(FALSE, TRUE, FALSE, FALSE, FALSE))
  expect_identical(
    fit$reason,
    c("no_events", NA, "no_nonevents", "below_min_per_class",
      "no_complete_cases")
  )
  expect_equal(fit$auc, c(NA, 0.5, NA, NA, NA))
  expect_null(fit$auc_2)
  expect_identical(attr(fit, "n_missing_cluster"), 1L)
  expect_identical(as.integer(attr(fit, "exclusions")), rep(1L, 4L))
  expect_equal(sum(fit$n_event + fit$n_nonevent + fit$n_missing) + 1, length(x))
  lo <- auc_by_cluster(x, e, g, min_per_class = 1)
  expect_equal(lo$auc, c(NA, 0.5, NA, 1, NA))
  expect_identical(attr(lo, "min_per_class"), 1L)
  none <- auc_by_cluster(x, e, g, min_per_class = 8)
  expect_false(any(none$included))
  expect_true(all(is.na(none$auc)))
})

test_that("the equal-cluster mean differs from a pooled-pair estimate", {
  g <- rep(c(1, 2), c(4, 8))
  e <- c(TRUE, TRUE, FALSE, FALSE, rep(c(TRUE, FALSE), 4))
  score <- c(1, 1, 2, 2, rep(c(9, 8), 4))
  a <- auc_by_cluster(score, e, g)
  d <- outer(score[e], score[!e], "-")
  pooled <- mean((d > 0) + (d == 0)/2)
  expect_identical(a$auc, c(0, 1))
  expect_identical(mean(a$auc), 0.5)
  expect_equal(pooled, 2/3)
  expect_false(isTRUE(all.equal(mean(a$auc), pooled)))
})

test_that("inputs outside the supported data contract are refused", {
  e <- c(FALSE, TRUE)
  invalid <- "dmar_argument_invalid"
  expect_error(auc_by_cluster(c(1, Inf), e, 1:2), class = invalid)
  expect_error(auc_by_cluster(c(1i, 2i), e, 1:2), class = invalid)
  expect_error(auc_by_cluster(1:2, e, NA_integer_ + 1:2), class = invalid)
  expect_error(auc_by_cluster(1:2, e, list(1, 2)), class = invalid)
  expect_error(auc_by_cluster(1:2, 0:1, 1:2), class = invalid)
  expect_error(auc_by_cluster(1:2, e, 1:2, score_2 = 1), class = invalid)
  expect_error(auc_by_cluster(1:2, e, 1:2, min_per_class = 0),
    class = "dmar_count_invalid"
  )
  expect_error(auc_by_cluster(1:2, e, 1:2, higher = 3), class = invalid)
})
