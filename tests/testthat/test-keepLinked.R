# One target and one query sequence of 10 Mb, so that no alignment of these
# tests covers half of a sequence, unless stated otherwise.
alignments <- function(target, query, tlength = 1e7, qlength = 1e7) {
  gb <- GBreaks(target = GRanges(target), query = GRanges(query))
  seqlengths(gb) <- setNames(rep(tlength, length(seqlevels(gb))), seqlevels(gb))
  q  <- gb$query
  seqlengths(q)  <- setNames(rep(qlength, length(seqlevels(q))), seqlevels(q))
  gb$query <- q
  gb
}

test_that("keepLinked keeps the groups of alignments that are near each other on both genomes", {
  # Three alignments that follow each other, one of them inverted, and one
  # that is far from them on both genomes.
  gb <- alignments(c("chrA:1001-2000:+", "chrA:3001-4000:-", "chrA:5001-6000:+", "chrA:9000001-9001000:+"),
                   c("chrB:1001-2000",   "chrB:3001-4000",   "chrB:5001-6000",   "chrB:5000001-5001000"))
  gb$score <- 1:4
  expect_identical(keepLinked(gb), gb[1:3])
  expect_identical(keepLinked(gb, count = 1), gb)
  expect_length(keepLinked(gb, count = 4), 0)
  # The order of the alignments is kept.
  expect_identical(keepLinked(gb[4:1]), gb[3:1])
  # Near on the target genome only: not linked.
  far <- alignments(c("chrA:1001-2000:+", "chrA:3001-4000:+", "chrA:5001-6000:+"),
                    c("chrB:1001-2000",   "chrB:3001-4000",   "chrC:5001-6000"))
  expect_length(keepLinked(far), 0)
  expect_identical(keepLinked(far, count = 2), far[1:2])
  # The examples of the help page
  expect_identical(keepLinked(exampleTranslocation, count = 2), exampleTranslocation[c(1, 3)])
  expect_length(keepLinked(exampleTranslocation), 0)
  expect_length(keepLinked(exampleTranslocation[0]), 0)
})

test_that("keepLinked links alignments that are at most 'distance' bases apart", {
  pair <- function(gap) alignments(c("chrA:1001-2000:+", paste0("chrA:", 2001 + gap, "-", 3000 + gap, ":+")),
                                   c("chrB:1001-2000",   paste0("chrB:", 2001 + gap, "-", 3000 + gap)))
  expect_length(keepLinked(pair(100), count = 2, distance = 100), 2)
  expect_length(keepLinked(pair(101), count = 2, distance = 100), 0)
  # The distance is measured on each genome.
  gb <- alignments(c("chrA:1001-2000:+", "chrA:2101-3000:+"), c("chrB:1001-2000", "chrB:2102-3001"))
  expect_length(keepLinked(gb, count = 2, distance = 100), 0)
  # Overlapping alignments are at a distance of zero.
  gb <- alignments(c("chrA:1001-2000:+", "chrA:1501-2500:+"), c("chrB:1001-2000", "chrB:3001-4000"))
  expect_length(keepLinked(gb, count = 2, distance = 1000), 2)
})

test_that("keepLinked links alignments that have at most 'tween' other alignments between them", {
  # On the target genome, two alignments with other sequences are between the
  # first and the last alignment with chrB.
  gb <- alignments(c("chrA:1001-2000:+", "chrA:3001-4000:+", "chrA:5001-6000:+", "chrA:7001-8000:+"),
                   c("chrB:1001-2000",   "chrC:1001-2000",   "chrD:1001-2000",   "chrB:3001-4000"))
  expect_identical(keepLinked(gb, count = 2, distance = 1e4, tween = 2), gb[c(1, 4)])
  expect_length(   keepLinked(gb, count = 2, distance = 1e4, tween = 1), 0)
  # The same on the query genome
  gb <- swap(gb)
  expect_length(keepLinked(gb, count = 2, distance = 1e4, tween = 2), 2)
  expect_length(keepLinked(gb, count = 2, distance = 1e4, tween = 1), 0)
})

test_that("keepLinked keeps the small groups that cover half of a sequence", {
  # Two alignments of 250 bases
  two <- \(tlength, qlength) alignments(c("chrA:1-250:+", "chrA:251-500:+"), c("chrB:1-250", "chrB:251-500"), tlength, qlength)
  expect_length(keepLinked(two(1000, 1e7)), 2)
  expect_length(keepLinked(two(1001, 1e7)), 0)
  expect_length(keepLinked(two(1e7, 1000)), 2)
  expect_length(keepLinked(two(1e7, 1001)), 0)
  # The widths are summed, even when the alignments overlap.
  gb <- alignments(c("chrA:1-300:+", "chrA:1-300:+"), c("chrB:1001-1300", "chrB:2001-2300"), tlength = 1000)
  expect_length(keepLinked(gb), 2)
  # Sequences of unknown length are not concerned.
  gb <- GBreaks(target = GRanges(c("chrA:1-250:+", "chrA:251-500:+")), query = GRanges(c("chrB:1001-1250", "chrB:1251-1500")))
  expect_length(keepLinked(gb), 0)
})

test_that("keepLinked sorts the alignments of same range as maf-linked does", {
  # A and X have the same target range and B follows them.  With tween = 0, A
  # and B are linked when X is sorted before A: by the name of the query
  # sequence, as text (Q10 before Q9), then by the position on it, whatever
  # the order of the alignments in the object.
  target <- c("T1:1000-2000:+", "T1:5000-6000:+", "T1:1000-2000:+")
  kept   <- function(query, order = 1:3)
    names(keepLinked(setNames(alignments(target, query), c("A", "B", "X"))[order], count = 2, distance = 1e5, tween = 0)) |> sort()
  expect_identical(kept(c("Q1:1000-1100", "Q1:1200-1300", "Q2:1000-1100")), character(0))
  expect_identical(kept(c("Q2:1000-1100", "Q2:1200-1300", "Q1:1000-1100")), c("A", "B"))
  expect_identical(kept(c("Q9:1000-1100", "Q9:1200-1300", "Q10:1000-1100"), order = 3:1), c("A", "B"))
  expect_identical(kept(c("Q1:1000-1100", "Q1:1200-1300", "Q1:5000-5100")), c("B", "X"))
  expect_identical(kept(c("Q1:1000-1100", "Q1:1200-1300", "Q1:100-200"), order = 3:1), c("A", "B", "X"))
  # A and X have the same query range: they are sorted by their position in
  # the object.
  query <- c("Q1:1000-2000", "Q1:5000-6000", "Q1:1000-2000")
  kept  <- function(target, order = 1:3)
    names(keepLinked(setNames(alignments(paste0(target, ":+"), query), c("A", "B", "X"))[order], count = 2, distance = 1e5, tween = 0)) |> sort()
  expect_identical(kept(c("T1:1000-1100", "T1:1200-1300", "T1:100-200")),               c("A", "X"))
  expect_identical(kept(c("T1:1000-1100", "T1:1200-1300", "T1:100-200"), order = 3:1),  c("A", "B", "X"))
})

test_that("keepLinked follows its definition on the simulations", {
  # 2,800 blocks of 90 bases, 10 bases apart, on about 300 sequences of each
  # genome.  The numbers of alignments kept are also those that the
  # maf-linked program of LAST (December 2026) keeps in this object.
  gb <- forceSeqLengths(combineObjects(loadSimulations()))
  compare <- function(object, count, distance, tween) {
    kept <- keepLinked(object, count, distance, tween)
    expect_identical(kept, object[bruteLinked(object, count, distance, tween)])
    length(kept)
  }
  expect_identical(compare(gb, 3,  10, 0), 1610L)
  expect_identical(compare(gb, 2, 110, 1), 2498L)
  expect_identical(compare(gb, 4, 310, 5), 2499L)
  expect_identical(compare(gb, 3, 1e6, 5), 2656L)
  expect_identical(compare(gb, 2,   0, 5),    0L)
  # Without the lengths of the sequences, the rule of the half is not applied.
  unknownLengths <- gb
  seqlengths(unknownLengths) <- NA
  query <- unknownLengths$query
  seqlengths(query) <- NA
  unknownLengths$query <- query
  expect_identical(compare(unknownLengths, 3,  10, 0), 1572L)
  expect_identical(compare(unknownLengths, 4, 310, 5), 2355L)
  expect_identical(compare(unknownLengths, 3, 1e6, 5), 2608L)
})

# Comparison with the maf-linked program of LAST, when it is installed.
# writeMinimalMaf() writes the coordinates of a GBreaks object in MAF format,
# with a placeholder instead of the aligned sequences, and the names of the
# alignments in the `a` lines; mafLinked() returns the names of the alignments
# that maf-linked keeps.
writeMinimalMaf <- function(gb, file) {
  tlength <- seqlengths(gb)[as.character(seqnames(gb))]
  qlength <- seqlengths(gb$query)[as.character(seqnames(gb$query))]
  minus   <- as.character(strand(gb)) == "-"
  # On the minus strand, MAF coordinates are those of the reverse complement.
  qstart  <- ifelse(minus, qlength - end(gb$query), start(gb$query) - 1L)
  writeLines(c("##maf version=1", "", paste0(
    "a score=0 id=", names(gb), "\n",
    "s ", seqnames(gb),       " ", start(gb) - 1L, " ", width(gb),       " + ",                        tlength, " N\n",
    "s ", seqnames(gb$query), " ", qstart,         " ", width(gb$query), " ", ifelse(minus, "-", "+"), " ", qlength, " N\n")),
    file)
}

mafLinked <- function(gb, count, distance, tween) {
  file <- tempfile(fileext = ".maf")
  on.exit(unlink(file))
  writeMinimalMaf(gb, file)
  values <- format(c(count, distance, tween), scientific = FALSE, trim = TRUE)
  out <- system2("maf-linked", c("-c", values[1], "-d", values[2], "-t", values[3], file), stdout = TRUE)
  sub(".* id=", "", grep("^a ", out, value = TRUE))
}

# Alignments whose coordinates are multiples of 100, so that many of them
# overlap or have the same range on a genome.
randomAlignments <- function(n) {
  tlength <- c(T1 = 1500L, T2 = 3000L, T10 = 3000L)
  qlength <- c(Q1 = 3000L, Q2 = 1500L, Q9 = 3000L, Q10 = 1500L)
  ranges  <- function() IRanges(sample(seq(1L, 1001L, 100L), n, TRUE),
                                width = sample(c(100L, 200L, 300L), n, TRUE))
  gb <- GBreaks(target = GRanges(sample(names(tlength), n, TRUE), ranges(), seqlengths = tlength,
                                 strand = sample(c("+", "-"), n, TRUE)),
                query  = GRanges(sample(names(qlength), n, TRUE), ranges(), seqlengths = qlength))
  names(gb) <- paste0("aln", seq_len(n))
  gb
}

test_that("keepLinked keeps the same alignments as maf-linked", {
  skip_if(Sys.which("maf-linked") == "", "The maf-linked program of LAST is not installed.")
  set.seed(1)
  for (i in 1:60) {
    gb       <- randomAlignments(sample(c(4, 8, 15, 40), 1))
    count    <- sample(1:4, 1)
    distance <- sample(c(0, 100, 300, 1000), 1)
    tween    <- sample(0:3, 1)
    expect_setequal(names(keepLinked(gb, count, distance, tween)),
                    mafLinked(gb, count, distance, tween))
  }
  # One-to-one alignments: the simulations, and the yeast example with the
  # default values.
  gb <- forceSeqLengths(combineObjects(loadSimulations()))
  names(gb) <- paste0("aln", seq_along(gb))
  expect_setequal(names(keepLinked(gb, 3, 10, 0)),  mafLinked(gb, 3, 10, 0))
  expect_setequal(names(keepLinked(gb, 4, 310, 5)), mafLinked(gb, 4, 310, 5))
  gb <- system.file("extdata/SacCer3__SacPar.gff3.gz", package = "GenomicBreaks") |>
    load_genomic_breaks() |> forceSeqLengths()
  names(gb) <- paste0("aln", seq_along(gb))
  expect_setequal(names(keepLinked(gb)), mafLinked(gb, 3, 1e6, 5))
})

test_that("keepLinked checks its arguments", {
  expect_error(keepLinked(exampleTranslocation, count = "a"),    "count")
  expect_error(keepLinked(exampleTranslocation, distance = -1),  "distance")
  expect_error(keepLinked(exampleTranslocation, tween = c(1, 2)), "tween")
})
