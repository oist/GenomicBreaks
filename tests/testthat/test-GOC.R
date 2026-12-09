test_that("GOC() of the man page examples", {
  expect_equal(GOC(exampleColinear), 1)
  expect_equal(GOC(exampleTranslocation), 0.5)
  expect_equal(GOC(exampleTranslocation, vicinity = 1), 0)
  expect_equal(GOC(exampleInversion), 1)
  expect_equal(GOC(exampleGenomicBreaks), 0.30813, tolerance = 1e-5)
})

test_that("GOC() ignores the strand of the query ranges", {
  set.seed(1)
  expect_equal(GOC(randomQueryStrands(exampleGenomicBreaks)), GOC(exampleGenomicBreaks))
})

test_that("debug = TRUE returns the columns of the computation", {
  expect_true(all(c("tfoll", "qfoll", "GOCi") %in% colnames(mcols(GOC(exampleInversion, debug = TRUE)))))
})
