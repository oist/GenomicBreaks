# Extra copies as duplicated segments; copies on the target genome from one-to-many alignments; reciprocal run.
source(file.path(Sys.getenv("CS_WORKDIR"), ".cache", "oik_common.R"))
aln <- file.path(cache, "m2o", "aln"); pc <- function(x) sprintf("%.1f", 100 * mean(x, na.rm = TRUE))
rep <- loadRepeats("OKI2018.I69"); repr <- reduce(unstrand(granges(rep)))
gm <- loadGenes("OKI2018.I69"); cds <- reduce(unstrand(granges(gm[gm$type %in% c("CDS", "exon")])))
frac <- function(g, s) { g <- unstrand(g); h <- suppressWarnings(findOverlaps(g, s)); w <- tapply(width(pintersect(g[queryHits(h)], s[subjectHits(h)])), factor(queryHits(h), seq_along(g)), sum, default = 0); as.numeric(w) / width(g) }
ld <- function(pair, rel) readRDS(file.path(aln, paste0(pair, ".", rel, ".rds")))
out <- list(); summ <- list()
for (id in c("Oki_Kum", "Oki_Osa")) {
  rid <- c(Oki_Kum = "Kum_Oki", Oki_Osa = "Osa_Oki")[[id]]
  o2o <- ld(id, "o2o"); m2o <- ld(id, "m2o"); o2m <- ld(id, "o2m"); m2of <- ld(id, "m2of"); o2of <- ld(id, "o2of"); rm2o <- ld(rid, "m2o"); ro2o <- ld(rid, "o2o")
  cat("\n==", id, "\n")
  d <- droppedAlignments(m2o, o2o); cat("default path: dropped", length(d), "of", length(m2o), "; another copy kept (covered >= 0.5):", sum(d$covered >= 0.5), "\n")
  df <- droppedAlignments(m2of, o2of); cat("--m2m path:   dropped", length(df), "of", length(m2of), "; another copy kept:", sum(df$covered >= 0.5), "\n")
  # Copies on the target genome: (1) one-to-many of this run, swapped; (2) many-to-one of the run with the genomes exchanged
  e1 <- droppedAlignments(swap(o2m), swap(o2o)); e2 <- droppedAlignments(rm2o, ro2o)
  cat(sprintf("copies on the target genome: swapped o2m: dropped %d of %d, another copy kept %d (%d bases of the target genome); exchanged run m2o: dropped %d of %d, another copy kept %d (%d bases)\n",
      length(e1), length(o2m), sum(e1$covered >= 0.5), sum(width(e1$query)[e1$covered >= 0.5]), length(e2), length(rm2o), sum(e2$covered >= 0.5), sum(width(e2$query)[e2$covered >= 0.5])))
  r1 <- reduce(unstrand(granges(e1$query[e1$covered >= 0.5]))); r2 <- reduce(unstrand(granges(e2$query[e2$covered >= 0.5])))
  cat(sprintf("  bases of the target genome in such copies: swapped o2m %d, exchanged run %d, common %d\n", sum(width(r1)), sum(width(r2)), sum(width(suppressWarnings(GenomicRanges::intersect(r1, r2))))))
  # Duplicated segments: target ranges of the extra copies found in the query genome
  x <- d[d$covered >= 0.5]
  seg <- reduce(unstrand(granges(x)), with.revmap = TRUE); n <- lengths(seg$revmap)
  near <- sapply(seg$revmap, function(i) all(!is.na(x$qdist[i]) & x$qdist[i] <= 1e4))
  fr <- frac(seg, repr); fc <- frac(seg, cds)
  cat(sprintf("segments of the target genome with extra copies in the query genome: %d, %d bases, median width %d; extra copies: 1 for %d, 2-4 for %d, 5 or more for %d (max %d); all copies within 10 kb of the kept one: %d; half or more in annotated repeats %s %%; half or more coding %s %%; neither %d, of which 1 kb or wider %d\n",
      length(seg), sum(width(seg)), as.integer(median(width(seg))), sum(n == 1), sum(n %in% 2:4), sum(n >= 5), max(n), sum(near), pc(fr >= 0.5), pc(fc >= 0.5), sum(fr < 0.5 & fc < 0.5), sum(fr < 0.5 & fc < 0.5 & width(seg) >= 1000)))
  summ[[id]] <- data.frame(pair = id, segments = length(seg), bases = sum(width(seg)), median_width = median(width(seg)), one_extra = sum(n == 1), two_to_four = sum(n %in% 2:4), five_or_more = sum(n >= 5),
                           all_within_10kb = sum(near), in_repeats_pct = pc(fr >= 0.5), coding_pct = pc(fc >= 0.5))
  k <- x$kept
  out[[id]] <- data.frame(pair = id, target = txt(x), strand = as.character(strand(x)), extra_copy_query = txt(x$query), width_target = width(x), covered = round(x$covered, 2),
                          kept_copy_query = txt(o2o$query[k]), kept_strand = as.character(strand(o2o))[k], qdist = x$qdist, inverted = x$inverted, score = score(x), in_repeats = round(frac(granges(x), repr), 2), coding = round(frac(granges(x), cds), 2))
  w <- order(-width(seg))[1:6]; print(data.frame(segment = txt(seg)[w], width = width(seg)[w], extra_copies = n[w], in_repeats = round(fr[w], 2), coding = round(fc[w], 2)))
  # Inverted copies next to the kept copy: the pattern of an inverted duplication
  cat("extra copies within 10 kb of the kept copy: direct", sum(x$qdist <= 1e4 & !x$inverted, na.rm = TRUE), ", inverted", sum(x$qdist <= 1e4 & x$inverted, na.rm = TRUE),
      "; within 1 kb: direct", sum(x$qdist <= 1e3 & !x$inverted, na.rm = TRUE), ", inverted", sum(x$qdist <= 1e3 & x$inverted, na.rm = TRUE), "; adjacent (0-10 bases): direct", sum(x$qdist <= 10 & !x$inverted, na.rm = TRUE), ", inverted", sum(x$qdist <= 10 & x$inverted, na.rm = TRUE), "\n")
  # Structural variants whose rearranged range is the kept copy of a pair
  sv <- iterateSVs(o2o); inv <- sv[sv$type == "Inv"]
  hit <- function(g, y, min = 0.5) { h <- findOverlaps(unstrand(granges(g)), unstrand(granges(y))); w <- width(pintersect(unstrand(granges(g))[queryHits(h)], unstrand(granges(y))[subjectHits(h)])); ok <- w / width(g)[queryHits(h)] >= min; split(subjectHits(h)[ok], factor(queryHits(h)[ok], seq_along(g))) }
  hh <- hit(inv, x)
  nearCol <- sapply(seq_along(inv), function(i) { j <- hh[[i]]; any(!is.na(x$qdist[j]) & x$qdist[j] <= 1e4 & x$inverted[j]) })
  cat(sprintf("inversions (%d): half or more of the inverted range has an extra copy in the query genome: %d; of which a copy within 10 kb of the kept one and on the other strand (colinear with the flanks): %d\n", length(inv), sum(lengths(hh) > 0), sum(nearCol)))
}
write.table(do.call(rbind, out), gzfile("m2o/extra_copies_query_genome.tsv.gz"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, summ), "m2o/duplicated_segments_summary.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
