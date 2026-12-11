gff <- function(rows) {
  f <- tempfile(fileext = ".gff3")
  writeLines(c("##gff-version 3", rows), f)
  f
}
matchRows <- c(
  "chrA\tmaf-convert\tmatch\t100\t190\t500\t+\t.\tID=m1;Name=chrB:100-190",
  "chrA\tmaf-convert\tmatch\t200\t290\t500\t-\t.\tID=m2;Name=chrB:300-390")

test_that("load_genomic_breaks() warns when a GFF3 file has no row of the requested type", {
  f <- gff(matchRows)
  expect_warning(gb <- load_genomic_breaks(f),
                 'No row of type "match_part" in the file, which has rows of type "match"')
  expect_length(gb, 0)
  expect_no_warning(gb <- load_genomic_breaks(f, type = "match"))
  expect_length(gb, 2)
  expect_identical(as.character(gb$query), c("chrB:100-190", "chrB:300-390"))
  expect_identical(as.character(strand(gb)), c("+", "-"))
})

test_that("load_genomic_breaks() does not warn on files with blocks of the requested type", {
  expect_no_warning(gb <- load_genomic_breaks(system.file("extdata/SacCer3__SacPar.gff3.gz", package = "GenomicBreaks")))
  expect_gt(length(gb), 0)
  # A file without any row gives an empty object, without a warning.
  expect_no_warning(gb <- load_genomic_breaks(gff(character(0))))
  expect_length(gb, 0)
})
