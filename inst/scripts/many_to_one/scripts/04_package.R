# Real-data run of the two prototype functions of the branch many_to_one (alignmentDepth(), droppedAlignments()).
source(file.path(Sys.getenv("CS_WORKDIR"), ".cache", "gbsetup.R"))
aln <- file.path(cache, "m2o", "aln")
pc <- function(x) sprintf("%.1f", 100 * mean(x, na.rm = TRUE))
out <- list(); reg <- list(); dro <- list()
for (id in c("Oki_Kum", "Oki_Osa")) {
  ld <- function(rel) { f <- file.path(aln, paste0(id, ".", rel, ".rds")); if (file.exists(f)) return(readRDS(f))
                        x <- load_genomic_breaks(file.path(aln, paste0(id, ".", rel, ".maf"))); saveRDS(x, f); x }
  t0 <- Sys.time(); o2o <- ld("o2o"); m2o <- ld("m2o"); o2m <- ld("o2m"); m2m <- ld("m2m")
  cat(sprintf("\n== %s: loaded in %.0f s; alignments o2o %d, m2o %d, o2m %d, m2m %d\n", id, as.numeric(Sys.time() - t0, units = "secs"), length(o2o), length(m2o), length(o2m), length(m2m)))
  # Alignments: depth
  t0 <- Sys.time(); a <- alignmentDepth(o2o, m2o); b <- alignmentDepth(o2o, o2m); cc <- alignmentDepth(o2o, m2m)
  cat(sprintf("alignmentDepth() three times: %.1f s\n", as.numeric(Sys.time() - t0, units = "secs")))
  cat("one-to-one alignments with a mean depth of 1.5 or more: m2o target", pc(a$tdepth >= 1.5), "%; o2m query", pc(b$qdepth >= 1.5), "%; m2m target", pc(cc$tdepth >= 1.5), "%; m2m query", pc(cc$qdepth >= 1.5), "%\n")
  cat("range of the depth of the one-to-one alignments: m2o query", range(a$qdepth), "; o2m target", range(b$tdepth), "; m2o target min", min(a$tdepth), "\n")
  # Dropped alignments
  t0 <- Sys.time(); d <- droppedAlignments(m2o, o2o); cat(sprintf("droppedAlignments(): %.1f s; dropped %d of %d\n", as.numeric(Sys.time() - t0, units = "secs"), length(d), length(m2o)))
  d$place <- ifelse(d$covered < 0.5, "no copy kept", ifelse(is.na(d$qdist), "kept copy on another sequence", ifelse(d$qdist <= 1e4, "kept copy within 10 kb", "kept copy farther on the sequence")))
  print(table(d$place, inverted = d$inverted, useNA = "ifany"))
  dd <- alignmentDepth(d, m2m); d$t_m2m <- dd$tdepth; d$q_m2m <- dd$qdepth
  dm <- alignmentDepth(d, m2o); d$t_m2o <- dm$tdepth
  cat("dropped, no copy kept: mean depth of m2o on the target range >= 1.5 (several query copies, none kept):", pc(d$t_m2o[d$place == "no copy kept"] >= 1.5),
      "%; mean depth of m2m on the query range >= 1.5 (several places on the target genome):", pc(d$q_m2m[d$place == "no copy kept"] >= 1.5), "%; neither:",
      pc(d$t_m2o[d$place == "no copy kept"] < 1.5 & d$q_m2m[d$place == "no copy kept"] < 1.5), "%\n")
  x <- as.data.frame(d); x$pair <- id; dro[[id]] <- x
  # Structural variants
  t0 <- Sys.time(); sv <- iterateSVs(o2o); cat(sprintf("iterateSVs(): %.0f s; %d structural variants\n", as.numeric(Sys.time() - t0, units = "secs"), length(sv)))
  s1 <- alignmentDepth(sv, m2o); s2 <- alignmentDepth(sv, o2m); s3 <- alignmentDepth(sv, m2m)
  x <- data.frame(pair = id, type = as.character(sv$type), name = sv$name, iteration = sv$iteration, tseq = as.character(seqnames(sv)), tstart = start(sv), tend = end(sv),
                  qseq = as.character(seqnames(sv$query)), qstart = start(sv$query), qend = end(sv$query),
                  tdepth_m2o = s1$tdepth, qdepth_o2m = s2$qdepth, tdepth_m2m = s3$tdepth, qdepth_m2m = s3$qdepth)
  out[[id]] <- x
  x$group <- ifelse(x$type == "Tra", "Tra", sub(" .*", "", x$name))
  cat("structural variants: mean depth of 1.5 or more (%), by kind of pattern\n")
  print(do.call(rbind, lapply(split(x, x$group), function(g) data.frame(n = nrow(g), m2o_target = pc(g$tdepth_m2o >= 1.5), o2m_query = pc(g$qdepth_o2m >= 1.5),
        either = pc(g$tdepth_m2o >= 1.5 | g$qdepth_o2m >= 1.5), m2m_target = pc(g$tdepth_m2m >= 1.5), m2m_query = pc(g$qdepth_m2m >= 1.5), m2m_either = pc(g$tdepth_m2m >= 1.5 | g$qdepth_m2m >= 1.5),
        m2m_10 = pc(g$tdepth_m2m >= 10 | g$qdepth_m2m >= 10), na = sum(is.na(g$tdepth_m2o))))))
  # Classes of regions of the target genome: bases aligned before the reduction
  wgc <- wholeGenomeClassification(o2o)
  red <- function(g) reduce(unstrand(granges(g)))
  cov1 <- list(m2o = red(m2o), o2m = red(o2m), m2m = red(m2m))
  cv <- coverage(granges(m2m)); deep <- function(k) { s <- slice(cv, lower = k, rangesOnly = TRUE); GRanges(rep(names(s), lengths(s)), unlist(s)) }
  cov1$m2m_2 <- deep(2); cov1$m2m_10 <- deep(10)
  r <- do.call(rbind, lapply(split(unstrand(granges(wgc)), wgc$type), function(g) {
    tot <- sum(as.numeric(width(g)))
    data.frame(regions = length(g), bases = tot, t(sapply(cov1, function(s) round(100 * sum(as.numeric(width(GenomicRanges::intersect(g, s)))) / tot, 1))))
  }))
  cat("classes of regions of the target genome (wholeGenomeClassification): % of their bases aligned in each relation\n"); print(r)
  r$pair <- id; r$class <- rownames(r); reg[[id]] <- r
}
write.table(do.call(rbind, out), "m2o/structural_variants_depth.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, reg), "m2o/target_region_classes_depth.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
x <- do.call(rbind, dro); x <- x[, !names(x) %in% c("query.strand", "aLength", "matches")]
write.table(x, gzfile("m2o/dropped_alignments.tsv.gz"), sep = "\t", quote = FALSE, row.names = FALSE)
