# Common setup for the investigation of windows with breakpoint reuse in the Oikopleura alignments
# (BreakpointsData 3.11.0 and the BSgenome packages of the same drat repository; LAST 1542 from the distribution).
source(file.path(Sys.getenv("CS_WORKDIR"), ".cache", "bp_common.R"))
suppressPackageStartupMessages({
  library(BSgenome); library(Biostrings)
  library(BSgenome.Oidioi.OIST.OKI2018.I69); library(BSgenome.Oidioi.OIST.OSKA2016v1.9); library(BSgenome.Oidioi.OIST.Bar2.p4)
  library(BSgenome.Oidioi.OIST.KUM.M3.7f); library(BSgenome.Oidioi.OIST.AOM.5.5f); library(BSgenome.Oidioi.genoscope.OdB3)
})
oikdir <- file.path(cache, "oik"); dir.create(oikdir, showWarnings = FALSE)
# One alignment per pair of lineages, and one per lineage (genomes as in vignettes/LoadGenomicBreaks.Rmd of LuscombeU_OikScrambling)
pairs <- data.frame(
  id      = c("Oki_Osa", "Oki_Bar", "Osa_Bar", "Oki_Kum", "Osa_Aom", "Bar_Nor"),
  file    = c("OKI2018_I69_1.0__OSKA2016v1.9", "OKI2018_I69_1.0__Bar2_p4", "OSKA2016v1.9__Bar2_p4", "OKI2018_I69_1.0__KUM-M3-7f", "OSKA2016v1.9__AOM-5-5f", "Bar2_p4__OdB3"),
  target  = c("OKI2018.I69", "OKI2018.I69", "OSKA2016v1.9", "OKI2018.I69", "OSKA2016v1.9", "Bar2.p4"),
  query   = c("OSKA2016v1.9", "Bar2.p4", "Bar2.p4", "KUM.M3.7f", "AOM.5.5f", "OdB3"),
  between = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
annotationDir <- c(OKI2018.I69 = "OKI2018_I69.v2", OSKA2016v1.9 = "OSKA2016v1.9", Bar2.p4 = "Bar2_p4.Flye", KUM.M3.7f = "KUM-M3-7f", AOM.5.5f = "AOM-5-5f", OdB3 = "OdB3")
genomeOf <- function(name) getBSgenome(name)
loadPair <- function(id) {
  p <- pairs[pairs$id == id, ]
  f <- file.path(oikdir, paste0(id, ".gb.rds"))
  if (file.exists(f)) return(readRDS(f))
  gb <- load_genomic_breaks(file.path(extdata, "Oidioi_pairwise_v3", paste0(p$file, ".gff.gz")), genomeOf(p$target), genomeOf(p$query))
  saveRDS(gb, f); gb
}
# Repeats, with the classes of OikScrambling:::loadAllRepeats()
loadRepeats <- function(genome) {
  f <- list.files(file.path(extdata, "Annotations", annotationDir[[genome]]), pattern = "repeats[.]gff$", full.names = TRUE)
  x <- suppressWarnings(rtracklayer::import(f))
  cl <- x$Target
  for (s in list(c('".*', ""), c("Motif:", ""), c("\\(.+)n", "tandem"), c("_family.*", ""), c("SINE.*", "SINE"), c("MITE.*", "MITE"), c("i69_juicer.*", "unknown"),
                 c("oska2016v1.9_.*", "unknown"), c("bar2_p4_.*", "unknown"), c("kum-m3-7f_.*", "unknown"), c("aom-5-5f_.*", "unknown"), c("Chr1", "unknown"), c("Chr2", "unknown"),
                 c("PAR", "unknown"), c("S107", "unknown"), c("S144", "unknown"), c("S215", "unknown"), c("XSR", "unknown"), c("YSR", "unknown"), c("contig.*", "unknown"),
                 c("HiC_scaffold_.*", "unknown"), c(".*-rich", "LowComplexity"), c("rnd.*", "rnd"))) cl <- sub(s[1], s[2], cl)
  x$Class <- cl
  x
}
# Gene models: genes and exons (or CDS) of the annotation file
loadGenes <- function(genome) {
  f <- list.files(file.path(extdata, "Annotations", annotationDir[[genome]]), pattern = "(gm[.]gff[.]gz|annot.*gff[.]gz)$", full.names = TRUE)
  suppressWarnings(rtracklayer::import(f))
}
txt <- function(gr) if (length(gr) == 0) character(0) else paste0(seqnames(gr), ":", start(gr), "-", end(gr))
quant <- function(x, p = c(0.05, 0.25, 0.5, 0.75, 0.95)) round(quantile(x, p, names = FALSE))
