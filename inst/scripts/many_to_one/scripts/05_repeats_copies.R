# Repeats and copy-number candidates from the many-to-one alignments (target genome: OKI2018.I69).
source(file.path(Sys.getenv("CS_WORKDIR"), ".cache", "oik_common.R"))
aln <- file.path(cache, "m2o", "aln")
pc <- function(x) sprintf("%.1f", 100 * mean(x, na.rm = TRUE))
rep <- loadRepeats("OKI2018.I69"); repr <- reduce(unstrand(granges(rep)))
gm <- loadGenes("OKI2018.I69"); cds <- reduce(unstrand(granges(gm[gm$type %in% c("CDS", "exon")])))
cat("annotation of OKI2018.I69: repeats", sum(as.numeric(width(repr))), "bases; CDS or exons", sum(as.numeric(width(cds))), "bases; types:", paste(names(table(gm$type)), collapse = ","), "\n")
share <- function(g, s) if (length(g) == 0) NA else round(100 * sum(as.numeric(width(GenomicRanges::intersect(g, s, ignore.strand = TRUE)))) / sum(as.numeric(width(g))), 1)
sl <- function(cv, lo, hi = Inf) { s <- slice(cv, lower = lo, upper = hi, rangesOnly = TRUE); GRanges(rep(names(s), lengths(s)), unlist(s)) }
tab <- list(); cnv <- list()
for (id in c("Oki_Kum", "Oki_Osa")) {
  ld <- function(rel, pair = id) { f <- file.path(aln, paste0(pair, ".", rel, ".rds")); if (file.exists(f)) return(readRDS(f))
                        x <- load_genomic_breaks(file.path(aln, paste0(pair, ".", rel, ".maf"))); saveRDS(x, f); x }
  o2o <- ld("o2o"); m2o <- ld("m2o"); o2m <- ld("o2m"); m2m <- ld("m2m"); m2of <- ld("m2of"); o2of <- ld("o2of")
  cat("\n==", id, "\n")
  # A. Depth classes on the target genome and annotation
  for (rel in c("m2m", "m2o", "m2of")) {
    cv <- coverage(granges(get(rel)))
    cl <- list(`1` = sl(cv, 1, 1), `2-9` = sl(cv, 2, 9), `10 or more` = sl(cv, 10))
    for (k in names(cl)) tab[[length(tab) + 1]] <- data.frame(pair = id, relation = rel, depth = k, regions = length(cl[[k]]), bases = sum(as.numeric(width(cl[[k]]))),
                                                             in_repeats = share(cl[[k]], repr), in_cds = share(cl[[k]], cds))
  }
  un <- gaps(reduce(unstrand(granges(m2m)))); un <- un[strand(un) == "*"]
  tab[[length(tab) + 1]] <- data.frame(pair = id, relation = "m2m", depth = "0", regions = length(un), bases = sum(as.numeric(width(un))), in_repeats = share(un, repr), in_cds = share(un, cds))
  # B. One-to-one alignments that are the best match of several regions of the query genome
  a <- alignmentDepth(o2o, m2o); inrep <- function(g) { h <- findOverlaps(g, repr, ignore.strand = TRUE); w <- tapply(width(pintersect(unstrand(granges(g))[queryHits(h)], repr[subjectHits(h)])), factor(queryHits(h), seq_along(g)), sum, default = 0); as.numeric(w) / width(g) }
  ir <- inrep(a)
  for (k in c(1.5, 2, 5, 10)) cat(sprintf("one-to-one alignments with m2o depth >= %-4s: %5d (%s %%); half or more in annotated repeats: %s %%; median width %d\n", k, sum(a$tdepth >= k), pc(a$tdepth >= k), pc(ir[a$tdepth >= k] >= 0.5), as.integer(median(width(a)[a$tdepth >= k]))))
  cat("all one-to-one alignments: half or more in annotated repeats:", pc(ir >= 0.5), "%\n")
  top <- a[order(-a$tdepth)][1:8]; h <- findOverlaps(top, rep, ignore.strand = TRUE)
  print(data.frame(range = txt(top), width = width(top), tdepth = round(top$tdepth, 1), repeat_class = sapply(seq_along(top), function(i) paste(unique(rep$Class[subjectHits(h)[queryHits(h) == i]]), collapse = ","))))
  # C. Copy-number candidates: one-to-one alignments with extra copies
  d <- droppedAlignments(m2o, o2o); d <- d[d$covered >= 0.5]
  e <- swap(droppedAlignments(swap(o2m), swap(o2o))); e <- e[e$covered >= 0.5]
  cat("extra copies in the query genome (dropped from m2o, another copy kept):", length(d), "; one-to-one alignments that have some:", length(unique(d$kept)), "\n")
  cat("extra copies in the target genome (dropped from o2m, another copy kept):", length(e), "; one-to-one alignments that have some:", length(unique(e$kept)), "\n")
  mk <- function(x, where) { n <- table(x$kept); k <- as.integer(names(n)); near <- tapply(!is.na(x$qdist) & x$qdist <= 1e4, x$kept, sum); inv <- tapply(x$inverted, x$kept, sum)
    data.frame(pair = id, extra_copies_in = where, target = txt(o2o[k]), query = txt(o2o$query[k]), width_target = width(o2o)[k], extra_copies = as.integer(n),
               within_10kb = as.integer(near[names(n)]), inverted = as.integer(inv[names(n)]), in_repeats = round(inrep(o2o[k]), 2)) }
  # for the copies in the target genome, the distance and the strand are on the target genome: recompute on the swapped objects
  es <- droppedAlignments(swap(o2m), swap(o2o)); es <- es[es$covered >= 0.5]; so <- swap(o2o)
  x1 <- mk(d, "query"); n <- table(es$kept); k <- as.integer(names(n))
  x2 <- data.frame(pair = id, extra_copies_in = "target", target = txt(so$query[k]), query = txt(so[k]), width_target = width(so$query)[k], extra_copies = as.integer(n),
                   within_10kb = as.integer(tapply(!is.na(es$qdist) & es$qdist <= 1e4, es$kept, sum)[names(n)]), inverted = as.integer(tapply(es$inverted, es$kept, sum)[names(n)]),
                   in_repeats = round(inrep(GRanges(so$query[k])), 2))
  cnv[[id]] <- rbind(x1, x2)
  for (x in list(x1, x2)) cat(sprintf("  copies in the %s genome: alignments with extra copies %d; 1 extra %d, 2-4 %d, 5 or more %d; all extra copies within 10 kb %d; half or more in annotated repeats %s %%; not in repeats (< 10 %%) %d, of which 1 kb or wider %d\n",
      x$extra_copies_in[1], nrow(x), sum(x$extra_copies == 1), sum(x$extra_copies %in% 2:4), sum(x$extra_copies >= 5), sum(x$within_10kb == x$extra_copies), pc(x$in_repeats >= 0.5), sum(x$in_repeats < 0.1), sum(x$in_repeats < 0.1 & x$width_target >= 1000)))
  # D. Reciprocal run: copies in the target genome seen as one-to-many here and as many-to-one in the swapped run
  rid <- c(Oki_Kum = "Kum_Oki", Oki_Osa = "Osa_Oki")[[id]]
  rm2o <- ld("m2o", rid); ro2o <- ld("o2o", rid); rd <- droppedAlignments(rm2o, ro2o); rd <- rd[rd$covered >= 0.5]
  cat(sprintf("reciprocal check: extra copies in %s seen in o2m of %s: %d alignments, %d bases; in m2o of %s: %d alignments, %d bases; bases in common %d\n", sub("_.*", "", id), id, length(es), sum(width(es$query)),
      rid, length(rd), sum(width(rd$query)), sum(width(GenomicRanges::intersect(unstrand(granges(es$query)), unstrand(granges(rd$query)))))))
  # E. One-to-one alignment by the two paths of the pipeline (default, and with --m2m)
  r1 <- reduce(unstrand(granges(o2o))); r2 <- reduce(unstrand(granges(o2of)))
  cat(sprintf("one-to-one by the default path: %d alignments, %d target bases; by the --m2m path: %d alignments, %d target bases; common %d; default only %d; --m2m only %d\n", length(o2o), sum(width(r1)), length(o2of), sum(width(r2)),
      sum(width(GenomicRanges::intersect(r1, r2))), sum(width(GenomicRanges::setdiff(r1, r2))), sum(width(GenomicRanges::setdiff(r2, r1)))))
}
tab <- do.call(rbind, tab); write.table(tab, "m2o/target_depth_classes_annotation.tsv", sep = "\t", quote = FALSE, row.names = FALSE); print(tab, row.names = FALSE)
cnv <- do.call(rbind, cnv); write.table(cnv, "m2o/copy_number_candidates.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("\nwidest copy-number candidates outside annotated repeats\n"); x <- cnv[cnv$in_repeats < 0.1, ]; print(head(x[order(-x$width_target), ], 12), row.names = FALSE)
