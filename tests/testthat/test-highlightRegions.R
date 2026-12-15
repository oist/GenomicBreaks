layerData <- function(p, geom) {
  built <- ggplot2::ggplot_build(p)$data
  i <- which(vapply(p$layers, \(l) inherits(l$geom, geom), logical(1)))
  if (length(i) == 0) return(NULL)
  built[[i[1]]]
}

test_that("svTypeOfAlignments gives the type of the structural variant of each alignment", {
  sv <- iterateSVs(exampleTranslocation)
  expect_identical(svTypeOfAlignments(exampleTranslocation, sv), c(NA, "Tra", NA))
  expect_identical(svTypeOfAlignments(exampleTranslocation, sv[0]), rep(NA_character_, 3))
  # The narrowest structural variant wins: in the clown inversion, the inner
  # inversion is inside the two larger ones.
  sv <- iterateSVs(exampleClownInversion)
  types <- svTypeOfAlignments(exampleClownInversion, sv)
  expect_length(types, length(exampleClownInversion))
  expect_true(all(types %in% c(NA, "Inv")))
})

test_that("highlightRegions puts the breakpoint dots on the corners of the rectangles", {
  for (gb in list(exampleInversion, exampleNestedInversions, exampleDoubleInversion1,
                  exampleTwinInversions, exampleClownInversion)) {
    sv <- iterateSVs(gb)
    p  <- highlightRegions(makeOxfordPlots(gb), sv, minPixels = 0)
    rect <- layerData(p, "GeomRect")
    dots <- layerData(p, "GeomPoint")
    expect_identical(nrow(dots), 2L * sum(sv$type == "Inv"))
    corners <- rbind(cbind(rect$xmin, rect$ymin), cbind(rect$xmin, rect$ymax),
                     cbind(rect$xmax, rect$ymin), cbind(rect$xmax, rect$ymax))
    onCorner <- apply(cbind(dots$x, dots$y), 1, \(d) any(abs(corners[, 1] - d[1]) < 1e-6 &
                                                         abs(corners[, 2] - d[2]) < 1e-6))
    expect_true(all(onCorner))
  }
})

test_that("highlightRegions has rectangles, arcs, or only dots", {
  gb <- exampleInversion
  sv <- iterateSVs(gb)
  p  <- makeOxfordPlots(gb)
  # The rectangle goes to the middles of the breakpoint regions.
  rect <- layerData(highlightRegions(p, sv), "GeomRect")
  middle <- function(gr) (start(gr) + end(gr)) / 2
  expect_equal(c(rect$xmin, rect$xmax), middle(sv$tbreaks[[1]]))
  # Two arcs per inversion, which meet at the dots when the lengths are equal.
  arcs <- layerData(highlightRegions(p, sv, shape = "arc"), "GeomPath")
  expect_length(unique(arcs$group), 2)
  dots <- layerData(highlightRegions(p, sv, shape = "arc"), "GeomPoint")
  ends <- do.call(rbind, lapply(split(arcs, arcs$group), \(a) a[c(1, nrow(a)), c("x", "y")]))
  expect_true(all(apply(ends, 1, \(e) any(abs(dots$x - e[1]) < 1e-6 & abs(dots$y - e[2]) < 1e-6))))
  # Only dots
  q <- highlightRegions(p, sv, shape = "none")
  expect_null(layerData(q, "GeomRect"))
  expect_identical(nrow(layerData(q, "GeomPoint")), 2L)
  # Nothing to draw
  expect_identical(length(highlightRegions(p, sv[0])$layers), length(p$layers))
  # Size cutoff: the rectangle is dropped, its dots are kept.
  q <- highlightRegions(p, sv, resolution = 2, minPixels = 1)
  expect_identical(nrow(layerData(q, "GeomRect")), 0L)
  expect_identical(nrow(layerData(q, "GeomPoint")), 2L)
  expect_error(highlightRegions(ggplot2::ggplot(), sv), "makeOxfordPlots")
})

test_that("addAdjacencies links the neighbours on each genome", {
  query <- c(1, 8, -6, -5, 3, 4, -2, 7, 9, 10)
  v <- integer(10)
  v[abs(query)] <- sign(query) * seq_along(query)
  gb <- permutationVectorToGBreaks(v)
  p  <- makeOxfordPlots(gb)
  # The first layer is the alignments; the links are in the last one.
  built <- ggplot2::ggplot_build(addAdjacencies(p, gb))$data
  links <- built[[length(built)]]
  expect_identical(nrow(links), 9L)
  # Each link starts where an alignment ends on the query genome, and goes to
  # where the next one starts, after the gap of 10 bases between blocks.
  expect_true(all(links$yend - links$y == 11))
  # On the target genome, each link goes to the right, over the gap.
  built <- ggplot2::ggplot_build(addAdjacencies(p, gb, genome = "target"))$data
  links <- built[[length(built)]]
  expect_identical(nrow(links), 9L)
  expect_true(all(links$xend - links$x == 11))
  # Both genomes, as arcs: four layers of curves at most, 18 links in all.
  q <- addAdjacencies(p, gb, genome = "both", style = "arc")
  curves <- vapply(q$layers, \(l) inherits(l$geom, "GeomCurve"), logical(1))
  expect_identical(sum(vapply(q$layers[curves], \(l) nrow(l$data), integer(1))), 18L)
  # minLength
  expect_identical(length(addAdjacencies(p, gb, minLength = 1e9)$layers), length(p$layers))
  expect_identical(length(addAdjacencies(p, gb[1])$layers), length(p$layers))
})

test_that("makeParallelPlot draws a pair of sequences and its inversions", {
  sv <- iterateSVs(exampleClownInversion)
  p  <- makeParallelPlot(exampleClownInversion, sv = sv)
  expect_true(inherits(p, "ggplot") || inherits(p, "ggplot2::ggplot"))
  built <- ggplot2::ggplot_build(p)$data
  polygons <- built[[which(vapply(p$layers, \(l) inherits(l$geom, "GeomPolygon"), logical(1)))]]
  expect_identical(length(unique(polygons$group)), length(exampleClownInversion))
  paths <- built[[which(vapply(p$layers, \(l) inherits(l$geom, "GeomPath"), logical(1)))[1]]]
  expect_length(unique(paths$group), sum(sv$type == "Inv"))
  # The labels give the length of the inversions, not their pattern name.
  texts <- built[[which(vapply(p$layers, \(l) inherits(l$geom, "GeomText") && ! is.null(l$mapping$label), logical(1)))]]
  expect_true(all(grepl("^[0-9.]+ (bp|kb)$", texts$label)))
  # Without structural variants, only the ribbons.
  q <- makeParallelPlot(exampleInversion)
  expect_false(any(vapply(q$layers, \(l) inherits(l$geom, "GeomPath"), logical(1))))
  expect_error(makeParallelPlot(exampleInversion, chrT = "chrT1", chrQ = "nope"), "No alignment")
})
