# zoomOn(): the part of the alignments that lies in a region of both genomes,
# checked against the definition applied base by base.

# The pairs of aligned bases of an object.  Without alignment gaps (ranges of
# the same width on both genomes), base k of the target range is aligned to
# base k of the query range, counted from its end on the minus strand.
basePairs <- function(gb) {
  stopifnot(all(width(gb) == width(gb$query)))
  as.character(unlist(lapply(seq_along(gb), \(i) {
    t <- start(gb)[i]:end(gb)[i]
    q <- start(gb$query)[i]:end(gb$query)[i]
    if (as.character(strand(gb))[i] == "-") q <- rev(q)
    paste(seqnames(gb)[i], t, seqnames(gb$query)[i], q)
  })))
}

# The pairs of aligned bases that are in the region, extended by `expand`
# times its width on each genome.
bruteZoom <- function(gb, region, expand) {
  tpad <- ceiling(expand * width(region))
  qpad <- ceiling(expand * width(region$query))
  as.character(unlist(lapply(seq_along(gb), \(i) {
    if (as.character(seqnames(gb))[i] != as.character(seqnames(region)) ||
        as.character(seqnames(gb$query))[i] != as.character(seqnames(region$query))) return(NULL)
    t <- start(gb)[i]:end(gb)[i]
    q <- start(gb$query)[i]:end(gb$query)[i]
    if (as.character(strand(gb))[i] == "-") q <- rev(q)
    keep <- t >= start(region) - tpad & t <= end(region) + tpad &
            q >= start(region$query) - qpad & q <= end(region$query) + qpad
    paste(seqnames(gb)[i], t[keep], seqnames(gb$query)[i], q[keep], recycle0 = TRUE)
  })))
}

test_that("an inversion is shown with part of its flanks", {
  sv <- findSVs(exampleInversion)
  z  <- zoomOn(exampleInversion, sv, expand = 0.5)
  expect_s4_class(z, "GBreaks")
  expect_equal(as.character(z), c("chrA:169-190:+", "chrA:210-291:-", "chrA:301-332:+"))
  expect_equal(as.character(z$query), c("chrB:169-190", "chrB:210-291", "chrB:301-332"))
  # Without expansion, only the rearranged range remains.
  expect_equal(as.character(zoomOn(exampleInversion, sv, expand = 0)), "chrA:210-291:-")
  # Flanks on the minus strand are cut from the other end of their query range.
  rev <- reverse(exampleInversion, query = TRUE)
  z   <- zoomOn(rev, findSVs(rev), expand = 0.5)
  expect_equal(as.character(z), c("chrA:169-190:-", "chrA:210-291:+", "chrA:301-332:-"))
  expect_equal(as.character(z$query), c("chrB:411-432", "chrB:310-391", "chrB:269-300"))
})

test_that("a structural variant of a later iteration is shown in the original object", {
  sv <- iterateSVs(exampleNestedInversions)
  z  <- zoomOn(exampleNestedInversions, sv[2], expand = 0.1)
  expect_equal(as.character(z), c("chrA:170-190:+", "chrA:200-290:-", "chrA:300-390:+",
                                  "chrA:400-490:-", "chrA:500-520:+"))
})

test_that("the zoom follows its definition base by base", {
  set.seed(1)
  n <- 0
  for (gb in c(loadSimulations(12), list(exampleInversion, exampleNestedInversions, exampleDoubleInversion1))) {
    # Regions: the structural variants, and the target range of one alignment
    # with the query range of another one, which cut alignments anywhere.
    sv <- findSVs(coalesce_contigs(gb))
    i  <- sample(length(gb), 4, replace = TRUE)
    j  <- sample(length(gb), 4, replace = TRUE)
    other <- GBreaks(target = granges(gb)[i], query = granges(gb$query)[j])
    regions <- c(granges(sv), granges(other))
    regions$query <- c(sv$query, other$query)
    regions <- as(regions, "GBreaks")
    for (k in seq_along(regions)) for (expand in c(0, 0.3, 1.7)) {
      z <- zoomOn(gb, regions[k], expand)
      expect_true(isSorted(z))
      expect_setequal(basePairs(z), bruteZoom(gb, regions[k], expand))
      n <- n + length(z)
    }
  }
  expect_gt(n, 300)
})

test_that("an alignment that passes by a corner of the region is not in it", {
  gb     <- GBreaks(target = GRanges("chrA:1-100:+"), query = GRanges("chrB:1-100"))
  corner <- GBreaks(target = GRanges("chrA:1-40"),    query = GRanges("chrB:61-100"))
  expect_length(zoomOn(gb, corner, expand = 0), 0)
  # On the minus strand, the same region holds the start of the alignment.
  strand(gb) <- "-"
  z <- zoomOn(gb, corner, expand = 0)
  expect_equal(as.character(z), "chrA:1-40:-")
  expect_equal(as.character(z$query), "chrB:61-100")
})

test_that("alignments with gaps are cut in proportion", {
  gb <- GBreaks(target = GRanges(c("chrA:101-200:+", "chrA:301-400:-")),
                query  = GRanges(c("chrB:1-50",      "chrB:101-150")))
  # Second half of the first alignment, on the target genome
  z <- zoomOn(gb, GBreaks(target = GRanges("chrA:151-200"), query = GRanges("chrB:1-50")), expand = 0)
  expect_equal(as.character(z), "chrA:151-200:+")
  expect_equal(as.character(z$query), "chrB:26-50")
  # First 10 bases of the second alignment on the query genome: the last 20
  # on the target genome, as it is on the minus strand.
  z <- zoomOn(gb, GBreaks(target = GRanges("chrA:301-400"), query = GRanges("chrB:101-110")), expand = 0)
  expect_equal(as.character(z), "chrA:381-400:-")
  expect_equal(as.character(z$query), "chrB:101-110")
})

test_that("the score is scaled and the other columns are kept", {
  gb <- coalesce_contigs(exampleInversion)
  gb$note <- c("x", "a", "y")
  z <- zoomOn(gb, findSVs(gb), expand = 0.5)
  expect_equal(z$note, c("x", "a", "y"))
  expect_identical(score(z), width(z))
  # Without score, no score is added.
  expect_null(score(zoomOn(exampleInversion, findSVs(exampleInversion))))
})

test_that("unstranded alignments are cut on each genome separately", {
  gb <- unstrand(exampleColinear3)
  region <- GBreaks(target = GRanges("chrA:150-250"), query = GRanges("chrB:180-320"))
  z <- zoomOn(gb, region, expand = 0)
  expect_equal(as.character(z), c("chrA:150-200", "chrA:201-250"))
  expect_equal(as.character(z$query), c("chrB:180-200", "chrB:201-300"))
})

test_that("empty objects, regions without alignment and wrong arguments", {
  sv <- findSVs(exampleInversion)
  expect_length(zoomOn(exampleInversion[0], sv), 0)
  elsewhere <- GBreaks(target = GRanges("chrA:1000-1100"), query = GRanges("chrB:1000-1100"))
  z <- zoomOn(exampleInversion, elsewhere)
  expect_s4_class(z, "GBreaks")
  expect_length(z, 0)
  # The moved range of a transposition has its flanks elsewhere on the query.
  expect_equal(as.character(zoomOn(exampleTranslocation, findSVs(exampleTranslocation))), "chrA:201-300:+")
  expect_error(zoomOn(exampleInversion, sv[0]), "one range or more")
  expect_error(zoomOn(exampleInversion, granges(sv)), "one range or more")
  expect_error(zoomOn(exampleInversion, sv, expand = -1), "non-negative")
})


test_that("a region of several ranges is merged into their range on each genome", {
  sv <- iterateSVs(exampleNestedInversions)
  z  <- zoomOn(exampleNestedInversions, sv, expand = 0.1)
  expect_identical(z, zoomOn(exampleNestedInversions, range(sv), expand = 0.1))
  # The outer inversion contains the inner one: it gives the same region.
  expect_identical(z, zoomOn(exampleNestedInversions, sv[2], expand = 0.1))
  # The alignments themselves as the region: all of them, uncut.
  expect_identical(zoomOn(exampleInversion, exampleInversion, expand = 0),
                   sort(exampleInversion, ignore.strand = TRUE))
  # Two structural variants apart: the region spans the alignments between them.
  gb <- permutationVectorToGBreaks(c(1, -2, 3, 4, 5, -6, 7))
  sv <- findSVs(gb)
  expect_identical(sv$name, c("Inv a", "Inv a"))
  z <- zoomOn(gb, sv, expand = 0)
  expect_identical(as.character(z), as.character(gb[2:6]))
  # Ranges on several pairs of sequences can not be merged.
  twoPairs <- GBreaks(target = GRanges(c("chrA:100-200", "chrA:300-400")),
                      query  = GRanges(c("chrB:100-200", "chrC:300-400")))
  expect_error(zoomOn(exampleInversion, twoPairs), "2 pairs of sequences")
})

test_that("a region on a sequence that the object does not have gives a warning", {
  # Sequences of the query genome can have other names than those of the
  # target genome: a region that uses the target names selects nothing.
  sameNames <- GBreaks(target = GRanges("chrA:100-300"), query = GRanges("chrA:100-300"))
  expect_warning(z <- zoomOn(exampleInversion, sameNames),
                 "query sequence of 'region' \\(chrA\\) is not a sequence of the query genome")
  expect_length(z, 0)
  otherTarget <- GBreaks(target = GRanges("chrZ:100-300"), query = GRanges("chrB:100-300"))
  expect_warning(zoomOn(exampleInversion, otherTarget),
                 "target sequence of 'region' \\(chrZ\\) is not a sequence of the target genome")
  # A region on known sequences without alignment gives no warning.
  elsewhere <- GBreaks(target = GRanges("chrA:1000-1100"), query = GRanges("chrB:1000-1100"))
  expect_no_warning(zoomOn(exampleInversion, elsewhere))
})
