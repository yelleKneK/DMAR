test_that("helmert_coding() yields an orthogonal contrast matrix", {
  M <- helmert_coding(5)
  res <- is_orthogonal_set(M)
  expect_equal(res$value[res$term == "all_orthogonal"], 1)
  expect_equal(res$value[res$term == "all_contrasts_sum_to_zero"], 1)
})

test_that("helmert_coding() level labels preserved", {
  M <- helmert_coding(c("base", "wk1", "wk2", "wk3"))
  expect_equal(rownames(M), c("base", "wk1", "wk2", "wk3"))
  expect_match(colnames(M), "_vs_prior")
})
