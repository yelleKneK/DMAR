test_that("effects_coding() default reference is the last level", {
  M <- effects_coding(c("a", "b", "c"))
  expect_equal(rownames(M), c("a", "b", "c"))
  expect_equal(colnames(M), c("a", "b"))
  expect_equal(M["c", ], c(a = -1, b = -1))
})

test_that("effects_coding() with explicit reference", {
  M <- effects_coding(c("low", "med", "high"), reference = "low")
  expect_equal(M["low", ], c(med = -1, high = -1))
})

test_that("effects_coding() column sums are zero", {
  M <- effects_coding(4)
  expect_true(all(abs(colSums(M)) < 1e-12))
})
