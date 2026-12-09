test_that("flagAll() names the arrangements found", {
  expect_equal(flagAll(exampleInversion, details = TRUE)$flagArrangement, c("X a Y", NA, NA))
  expect_equal(flagAll(exampleDoubleInversion1, details = TRUE)$flagArrangement,
               c("X b c A Y", NA, NA, NA, NA))
  expect_null(flagAll(exampleInversion)$flagArrangement)
})

test_that("flagAll() passes tol to the flag functions", {
  # The widest gap between the ranges of exampleInversion is 19 bases.
  expect_equal(flagAll(exampleInversion, tol = 19)$flag, c("Inv", NA, NA))
  expect_true(all(is.na(flagAll(exampleInversion, tol = 18)$flag)))
})
