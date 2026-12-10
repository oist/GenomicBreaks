# A many-to-one alignment: the alignments of exampleColinear5, a second copy of
# its first range, inverted, and an alignment in its first bridge region.
manyToOne <- c(exampleColinear5,
               GBreaks(target = GRanges(c("chrA:100-190:-", "chrA:191-199:+")),
                       query  = GRanges(c("chrB:1-91",      "chrB:591-599"))))

test_that("alignmentDepth() counts the alignments that cover each range", {
  d <- alignmentDepth(exampleColinear5, manyToOne)
  expect_equal(d$tdepth, c(2, 1, 1, 1, 1))
  expect_equal(d$qdepth, c(1, 1, 1, 1, 1))
  # The object is otherwise unchanged.
  d$tdepth <- d$qdepth <- NULL
  expect_identical(d, exampleColinear5)
  # An object has a depth of 1 on itself when its ranges do not overlap.
  d <- alignmentDepth(exampleColinear5, exampleColinear5)
  expect_equal(d$tdepth, rep(1, 5))
  expect_equal(d$qdepth, rep(1, 5))
})

test_that("alignmentDepth() reports mean depths", {
  # A copy of the first third of the first range (91 bases, 30 copied).
  m <- c(exampleColinear5,
         GBreaks(target = GRanges("chrA:100-129:+"), query = GRanges("chrB:1-30")))
  expect_equal(alignmentDepth(exampleColinear5, m)$tdepth[1], 1 + 30 / 91)
  # Agreement with coverage() on arbitrary ranges
  set.seed(1)
  m <- GBreaks(target = GRanges("chrA", IRanges(sample(900, 50), width = sample(100, 50, TRUE))),
               query  = GRanges("chrB", IRanges(sample(900, 50), width = sample(100, 50, TRUE))))
  gb <- GBreaks(target = GRanges("chrA", IRanges(seq(1, 901, 100), width = 100)),
                query  = GRanges("chrB", IRanges(seq(51, 951, 100), width = 40)))
  meanCoverage <- function(gr, sub) {
    cv <- as.numeric(coverage(sub, width = 1100)[[1]])
    sapply(seq_along(gr), function(i) mean(cv[start(gr)[i]:end(gr)[i]]))
  }
  d <- alignmentDepth(gb, m)
  expect_equal(d$tdepth, meanCoverage(granges(gb), granges(m)))
  expect_equal(d$qdepth, meanCoverage(gb$query, m$query))
  # The two genomes are treated in the same way.
  s <- alignmentDepth(swap(gb), swap(m))
  expect_equal(s$tdepth, d$qdepth)
  expect_equal(s$qdepth, d$tdepth)
})

test_that("alignmentDepth() handles unaligned regions and widths of zero", {
  b <- alignmentDepth(bridgeRegions(exampleColinear5), manyToOne)
  expect_equal(b$tdepth, c(1, 0, 0, 0))
  expect_equal(b$qdepth, c(0, 0, 0, 0))
  b <- alignmentDepth(bridgeRegions(exampleColinear3), exampleColinear3)
  expect_identical(b$tdepth, c(NA_real_, NA_real_))
  expect_identical(b$qdepth, c(NA_real_, NA_real_))
  e <- alignmentDepth(exampleColinear5[0], manyToOne)
  expect_identical(e$tdepth, numeric(0))
  expect_identical(e$qdepth, numeric(0))
})

test_that("alignmentDepth() reports the depth of the rearranged ranges", {
  sv <- findSVs(exampleInversion)
  expect_equal(alignmentDepth(sv, exampleInversion)$tdepth, 1)
  expect_equal(alignmentDepth(sv, exampleInversion)$qdepth, 1)
  # A second copy of the inverted range
  m <- c(exampleInversion,
         GBreaks(target = GRanges("chrA:210-291:+"), query = GRanges("chrB:1-82")))
  d <- alignmentDepth(sv, m)
  expect_equal(d$tdepth, 2)
  expect_equal(d$qdepth, 1)
  # Windows and the structural variants of iterateSVs() have the same columns.
  expect_equal(alignmentDepth(findWindows(exampleInversion), m)$tdepth, 2)
  expect_equal(alignmentDepth(iterateSVs(exampleInversion), m)$tdepth, 2)
  # Moved ranges
  tra <- findSVs(exampleTranslocation)
  expect_equal(alignmentDepth(tra, exampleTranslocation)$tdepth, 1)
  expect_equal(alignmentDepth(tra, exampleTranslocation)$qdepth, 1)
})

test_that("alignmentDepth() leaves out the breakpoint regions within a window", {
  # Twin inversions with 9 unaligned bases between them on each genome
  twin <- GBreaks(target = GRanges(c("chrA:100-190:+", "chrA:210-250:-", "chrA:260-291:-", "chrA:301-400:+")),
                  query  = GRanges(c("chrB:100-190",   "chrB:210-250",   "chrB:260-291",   "chrB:301-400")))
  w <- findWindows(twin)
  expect_identical(w$name, "Twi a b")
  expect_identical(width(w), 82L)
  # The junction between the two inverted ranges is not aligned, and not counted.
  expect_equal(alignmentDepth(w, twin)$tdepth, 1)
  expect_equal(alignmentDepth(w, twin)$qdepth, 1)
  # An alignment in that junction only is not counted either...
  m <- c(twin, GBreaks(target = GRanges("chrA:251-259:+"), query = GRanges("chrB:1-9")))
  expect_equal(alignmentDepth(w, m)$tdepth, 1)
  # ... whereas a second copy of one inverted range is.
  m <- c(twin, GBreaks(target = GRanges("chrA:210-250:+"), query = GRanges("chrB:1-41")))
  expect_equal(alignmentDepth(w, m)$tdepth, 1 + 41 / 73)
  # Without the breakpoint regions of the window, the junction would count.
  plain <- GBreaks(target = granges(w), query = w$query)
  expect_equal(alignmentDepth(plain, twin)$tdepth, 73 / 82)
})

test_that("droppedAlignments() finds the alignments absent from the one-to-one object", {
  d <- droppedAlignments(manyToOne, exampleColinear5)
  expect_identical(granges(d), granges(manyToOne)[6:7])
  expect_identical(d$query, manyToOne$query[6:7])
  expect_equal(d$covered, c(1, 0))
  expect_identical(d$kept, c(1L, NA))
  expect_identical(d$qdist, c(8L, NA))
  expect_identical(d$inverted, c(TRUE, NA))
  # Nothing is dropped from the one-to-one alignment itself, or when the
  # one-to-one alignments are parts of the many-to-one alignments.
  expect_length(droppedAlignments(exampleColinear5, exampleColinear5), 0)
  part <- exampleColinear5
  part <- narrow(part, start = 11)
  part$query <- narrow(part$query, start = 11)
  expect_length(droppedAlignments(exampleColinear5, part), 0)
  expect_identical(colnames(mcols(droppedAlignments(exampleColinear5, part))),
                   c("query", "covered", "kept", "qdist", "inverted"))
  # Nor when the one-to-one alignments extend beyond them, as when they were
  # reduced from other alignments of the same genomes.
  expect_length(droppedAlignments(part, exampleColinear5), 0)
  expect_identical(droppedAlignments(c(part, manyToOne[6:7]), exampleColinear5)$kept, c(1L, NA))
})

test_that("droppedAlignments() tells where the kept copy is", {
  # Same strand, other sequence: the distance is NA.
  other <- GRanges("chrC:1-91")
  seqlevels(other) <- c("chrB", "chrC")
  m <- c(exampleColinear5, GBreaks(target = GRanges("chrA:100-190:+"), query = other))
  d <- droppedAlignments(m, exampleColinear5)
  expect_equal(d$covered, 1)
  expect_identical(d$kept, 1L)
  expect_identical(d$qdist, NA_integer_)
  expect_identical(d$inverted, FALSE)
  # A copy that overlaps two ranges is compared with the one that covers most of it.
  m <- c(exampleColinear5,
         GBreaks(target = GRanges("chrA:171-250:+"), query = GRanges("chrB:11-90")))
  d <- droppedAlignments(m, exampleColinear5)
  expect_equal(d$covered, (20 + 51) / 80)
  expect_identical(d$kept, 2L)
  # The same target and query ranges on the other strand: another alignment.
  m <- c(exampleColinear5,
         GBreaks(target = GRanges("chrA:100-190:-"), query = GRanges("chrB:100-190")))
  d <- droppedAlignments(m, exampleColinear5)
  expect_identical(granges(d), granges(m)[6])
  expect_identical(d$kept, 1L)
  expect_identical(d$qdist, 0L)
  expect_identical(d$inverted, TRUE)
})

test_that("objects of one pair of genomes can name different sequences", {
  # Alignment files name only the sequences that are aligned.
  gb <- exampleColinear5
  seqlevels(gb) <- c("chrA", "chrZ")
  m <- manyToOne
  extra <- GRanges("chrC:1-91")
  seqlevels(extra) <- c("chrB", "chrC")
  m <- c(m, GBreaks(target = GRanges("chrA:200-290:+"), query = extra))
  expect_no_warning(d <- alignmentDepth(gb, m))
  expect_equal(d$tdepth, c(2, 2, 1, 1, 1))
  expect_identical(seqlevels(d), seqlevels(gb))
  expect_no_warning(d <- droppedAlignments(m, gb))
  expect_length(d, 3)
  expect_identical(seqlevels(d$query), seqlevels(m$query))
  expect_identical(d$qdist, c(8L, NA, NA))
  # No sequence in common: most often the genomes are exchanged.
  w <- capture_warnings(d <- alignmentDepth(exampleColinear5, swap(manyToOne)))
  expect_identical(w, paste("The two objects have no sequence name in common on the",
                            c("target", "query"), "genome."))
  expect_equal(d$tdepth, rep(0, 5))
  w <- capture_warnings(droppedAlignments(swap(manyToOne), exampleColinear5))
  expect_identical(w, paste("The two objects have no sequence name in common on the",
                            c("target", "query"), "genome."))
})
