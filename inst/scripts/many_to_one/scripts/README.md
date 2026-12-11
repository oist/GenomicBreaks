# Scripts of the exploration of many-to-one alignments (2026-12-10)

Written by Claude Fable 5.2 (Anthropic), prompted by Charles Plessy.  They are the scripts as they were run in the session, not a
package: paths go through the environment variable `CS_WORKDIR` (scratch files in `$CS_WORKDIR/.cache/m2o`, genomes as FASTA in
`$CS_WORKDIR/.cache/oik/genomes`), and `gbsetup.R`, `bp_common.R` and `oik_common.R` come from the scripts of the previous
investigation (neighbouring inversions), with GenomicBreaks on the branch `many_to_one`.  `gbsetup.R` sources the R files of a
working copy and loads the compiled MAF reader of the session: with the package installed, replace its content by
`library(GenomicBreaks)` and a definition of `cache`.

Needs: LAST (lastdb, last-train, lastal, last-split, maf-convert; version 1542 was used), GenomicBreaks (branch `many_to_one`),
BreakpointsData 3.11.0 and the BSgenome.Oidioi packages for the annotation.

Order:

1. `m2o_align.sh <pair> <target> <query>`: default path of nf-core/pairgenomealign 3.0.4 (many-to-one, then one-to-one).
2. `m2m_align.sh <pair> <target> <query>`: path of `--m2m` (many-to-many, many-to-one, one-to-many, one-to-one).
3. `lib.R`: reader of the LAST tabular files; `01_depth.R`: bases by depth of coverage; `02_dropped.R`: what the reduction removes.
4. `03_previous_ranges.R`: flags on the ranges of the previous report.
5. `04_package.R`, `05_repeats_copies.R`, `06_copies.R`: `alignmentDepth()` and `droppedAlignments()` on the alignments;
   structural variants, region classes, repeats, segments with extra copies.  The table `copy_number_candidates.tsv` that
   `05_repeats_copies.R` writes was replaced by the tables of `06_copies.R` and is not kept.
