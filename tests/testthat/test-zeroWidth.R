# Zero-width ranges, such as the mapped regions between adjacent alignments.

test_that("zero-width bridges are colinear with their flanks", {
  for (gb in list(withBridges(exampleColinear3),
                  withStrandedBridges(exampleColinear3),
                  withStrandedBridges(reverse(exampleColinear3, query = TRUE) |> sort(ignore.strand = TRUE)))) {
    expect_true(any(width(gb) == 0))
    expect_equal(as.vector(flagColinearAlignments(gb)$colinear), c(TRUE, TRUE, TRUE, TRUE, FALSE))
    expect_equal(as.character(flagPairs(gb)$pairs), c("Col", "Col", "Col", "Col", "Bnd"))
    expect_length(findSVs(gb), 0)
    expect_length(coalesce_contigs(gb), 1)
  }
})

test_that("mapped regions of width zero on one genome are colinear with their flanks", {
  zeroOnQuery  <- GBreaks(target = GRanges(c("chrA:100-189:+", "chrA:190-199:*", "chrA:200-289:+")),
                          query  = GRanges(c("chrB:100-189",   "chrB:190-189",   "chrB:190-279")))
  zeroOnTarget <- GBreaks(target = GRanges(c("chrA:100-189:+", "chrA:190-189:*", "chrA:190-279:+")),
                          query  = GRanges(c("chrB:100-189",   "chrB:190-199",   "chrB:200-289")))
  for (gb in list(zeroOnQuery, zeroOnTarget)) {
    expect_equal(as.vector(flagColinearAlignments(gb)$colinear), c(TRUE, TRUE, FALSE))
    expect_equal(as.character(flagPairs(gb)$pairs), c("Col", "Col", "Bnd"))
  }
})

test_that("zero-width bridges change neither the flags nor the structural variants", {
  flags <- function(gb) {
    data.frame(col = as.vector(flagColinearAlignments(gb)$colinear),
               pairs = as.character(flagPairs(gb)$pairs))
  }
  # The structural variants, without their positions in the object
  svs <- function(gb) {
    sv <- findSVs(gb)
    paste(as.character(granges(sv)), as.character(sv$query), sv$type, sv$name,
          vapply(as.list(sv$tbreaks), \(g) paste(as.character(g), collapse = " "), ""),
          vapply(as.list(sv$qbreaks), \(g) paste(as.character(g), collapse = " "), ""))
  }
  nSVs <- 0
  for (gb in loadSimulations(8)) {
    gb <- adjacent(gb)
    ref <- flags(gb)
    refSVs <- svs(gb)
    nSVs <- nSVs + length(refSVs)
    for (b in list(withBridges(gb), withStrandedBridges(gb))) {
      isBridge <- width(b) == 0
      expect_equal(sum(!isBridge), length(gb))
      fb <- flags(b)
      expect_equal(fb[!isBridge, ], ref, ignore_attr = TRUE)
      # Bridges are colinear with the next range.
      expect_true(all(fb$col[isBridge]))
      expect_true(all(fb$pairs[isBridge] == "Col"))
      expect_equal(svs(b), refSVs)
      expect_equal(as.character(coalesce_contigs(b)), as.character(coalesce_contigs(gb)))
    }
  }
  expect_gt(nSVs, 0)
})

test_that("precedeZW() and followZW() equal precede() and follow() without zero-width ranges", {
  for (gb in loadSimulations(10)) {
    expect_identical(precedeZW(gb), precede(gb))
    expect_identical(followZW(gb),  follow(gb))
    expect_identical(precedeZW(gb$query, ignore.strand = TRUE), precede(gb$query, ignore.strand = TRUE))
  }
})
