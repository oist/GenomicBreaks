# Many-to-one alignments in GenomicBreaks: exploration

2026-12-10. Analysis by Claude Fable 5.2 (Anthropic), prompted by Charles Plessy.

A record: nothing in the package runs the scripts of this directory.  The record of the functions written for this exploration (`alignmentDepth()`, `droppedAlignments()`) is in the section _Many-to-one alignments_ of `AGENTS.md`.

Question: how to use the alignments that the pipeline makes before the reduction to one-to-one, to detect copy-number differences, to flag the repeat copies that receive many alignments, and to report what other pipelines report and GenomicBreaks does not.

## Summary

1. A one-to-one alignment plus the many-to-one alignment of the same run tells, for any range, how many regions of the other genome align to it. Two functions on the branch `many_to_one` use this: `alignmentDepth()` (mean depth of a range, on each genome) and `droppedAlignments()` (the alignments that the reduction removed, and where the kept copy is).
2. Between lineages the calls of inversions barely depend on the reduction: 1.3 % of the inversions have another confident copy, 1.8 % any similar sequence. Within a lineage 13 % and 48 %. For transpositions: 19 % and 28 % between lineages, 59 % and 95 % within. This repeats, with another method, the result of the sequence searches of the previous report.
3. The reduction removes 11 % of the query genome within a lineage (7.1 of 64.7 Mb) and 5 % between lineages (2.9 of 56.4 Mb). Within a lineage, 56 % of it is extra copies of a sequence whose other copy is kept; between lineages 37 %. Most of the rest is sequence with several equally good copies, of which none is kept.
4. One-to-one alignments that are the best match of five or more regions of the other genome are annotated repeats at 82 % (within a lineage; 17.5 % for all alignments).
5. Between lineages, the segments that have extra copies in the other genome are mostly coding (66 %), not repeats (7 %): gene copies. Within a lineage half are annotated repeats.
6. Unaligned sequence: within a lineage 50 to 65 % of the bases of bridge and breakpoint regions have a similar sequence somewhere in the other genome; between lineages 5 to 12 %.
7. Two points for nf-core/pairgenomealign: in the many-to-one files made here it is the query genome that is used at most once, the opposite of the sentence in `docs/output.md`; and the default run does not publish its many-to-one file.

## Data

- Genomes: OKI2018.I69 (target), KUM.M3.7f (same lineage) and OSKA2016v1.9 (other lineage), from the `BSgenome.Oidioi.*` packages. Pairs: `Oki_Kum`, `Oki_Osa`, and the same with the genomes exchanged (`Kum_Oki`, `Osa_Oki`).
- Alignments: LAST 1542 with the commands of nf-core/pairgenomealign 3.0.4 (`conf/modules.config`), seed RY4. Default path: `lastal --split-f=MAF+ -C2 -D1e9` (many-to-one, `m2o`), then `last-split --reverse -m1e-5` (one-to-one, `o2o`). Path of `--m2m`: `lastal` (many-to-many, `m2m`), `last-split -m1e-5` (`m2o`, here `m2of`), `last-split --reverse -m1e-5` of `m2m` (one-to-many, `o2m`) and of that `m2o` (`o2o`, here `o2of`). About one minute per pair, direction and path on two cores.
- Annotation of OKI2018.I69: repeats and gene models of `BreakpointsData` 3.11.0.
- Code: GenomicBreaks, branch `many_to_one` (based on `triple_inversions`).

The pipeline release uses LAST 1652; the alignments here are not those of `BreakpointsData`.

## Which genome is used once

Largest depth of coverage (number of alignments over one base):

| Pair | Relation | Target genome | Query genome |
|---|---|---|---|
| Oki_Kum | m2m | 41 | 25 |
| Oki_Kum | m2o (default path) | 18 | 1 |
| Oki_Kum | m2o (`--m2m` path) | 16 | 1 |
| Oki_Kum | o2m | 1 | 9 |
| Oki_Kum | o2o | 1 | 1 |
| Oki_Osa | m2o (default path) | 45 | 1 |
| Oki_Osa | o2m | 1 | 20 |

In `m2o`, each base of the query genome is aligned at most once, and a base of the target genome can be aligned to several regions of the query genome. `docs/output.md` of release 3.0.4 says of `m2o` that "regions of the target genome are matched at most once by the query genome". Full table: `depth_by_relation.tsv`.

So:

- depth of `m2o` on the target genome: number of regions of the query genome whose best match is there. Above 1: more copies in the query genome.
- depth of `o2m` on the query genome: the same for copies in the target genome. The `m2o` of the run with the genomes exchanged gives the same information.
- depth of `m2m` on either genome: number of similar sequences in the other genome, best or not.

## What the reduction removes

Alignments of the default `m2o`, by what `o2o` keeps of them (a range of `o2o` overlaps them on both genomes):

| | Oki_Kum | Kum_Oki | Oki_Osa | Osa_Oki |
|---|---|---|---|---|
| Many-to-one alignments | 31,304 | 29,636 | 36,853 | 37,239 |
| Kept (95 % or more of the target range) | 15,378 | 15,291 | 30,336 | 30,729 |
| Shortened | 1,021 | 930 | 357 | 234 |
| Dropped, another copy kept | 9,047 | 7,862 | 1,800 | 2,051 |
| – kept copy on another sequence | 7,329 | 5,206 | 1,232 | 1,201 |
| – same sequence, farther than 10 kb | 1,194 | 2,114 | 460 | 660 |
| – within 10 kb, same strand | 363 | 371 | 97 | 171 |
| – within 10 kb, other strand | 161 | 171 | 11 | 19 |
| Dropped, no copy kept | 5,858 | 5,553 | 4,360 | 4,225 |
| Query bases aligned in `m2o` and not in `o2o` (Mb) | 7.10 | 6.92 | 2.92 | 3.57 |
| – in dropped alignments, another copy kept | 3.97 | 3.39 | 1.07 | 1.51 |
| – in dropped alignments, no copy kept | 2.47 | 2.72 | 1.67 | 1.87 |

"Another copy kept": half or more of the target range is aligned in `o2o` to another region of the query genome. "No copy kept": in `Oki_Kum`, 70 % of these alignments share their target range with other alignments of `m2o` (several copies in the query genome, none better than the others), and 90 % have a query range that aligns to several places of the target genome in `m2m`; 3 % have neither. In `Oki_Osa`: 68 %, 35 % and 18 %. Their `mismap` in the file has a median of 3e-4 (`Oki_Kum`) and 4e-6 (`Oki_Osa`), against 1e-10 for the kept alignments. Tables: `m2o_reduction_summary.tsv`, `m2o_alignments_classified.tsv.gz`, `dropped_alignments.tsv.gz`.

## Functions (branch `many_to_one`)

- `alignmentDepth(gb, m)`: adds `tdepth` and `qdepth` to `gb`, the mean number of alignments of `m` that cover each range on the target and on the query genome. `gb` can hold alignments, structural variants, windows or bridge regions; breakpoint regions inside a window are left out. 0.2 s per call here.
- `droppedAlignments(m, gb)`: the alignments of `m` that no range of `gb` overlaps on both genomes, with `covered` (fraction of the target range aligned in `gb`), `kept` (position in `gb` of the kept copy), `qdist` (distance to it on the query genome) and `inverted`. Its counts on the four pairs are those of the table above, which was first computed outside the package from the LAST tabular files.
- The MAF reader no longer copies its vectors at each alignment, nor makes one R string per base: 0.3 to 0.4 s instead of 26 to 50 s for the three files of `Oki_Osa`, with identical results. The four files of `Oki_Kum` took 426 s with the former reader, mostly for `m2m` (120,581 alignments, 210 MB).

## Results

### Structural variants and copies

`iterateSVs()` on the one-to-one alignments made here, then `alignmentDepth()`. Percentage of structural variants with a mean depth of 1.5 or more:

| | Oki_Kum (within a lineage) | | | Oki_Osa (between lineages) | | |
|---|---|---|---|---|---|---|
| | n | `m2o` target or `o2m` query | `m2m`, either genome | n | `m2o` target or `o2m` query | `m2m`, either genome |
| `Inv` (single, nested) | 129 | 13.2 | 48.1 | 716 | 1.3 | 1.8 |
| Inversions of `Twi a b` | 8 | 12.5 | 50.0 | 226 | 1.3 | 1.3 |
| `Tra` | 2,392 | 59.1 | 94.7 | 689 | 19.3 | 27.7 |

The first column of each pair counts confident copies (the other genome has more copies of the range); the second counts any similar sequence. Table: `structural_variants_depth.tsv`.

Same ranges as the previous report (alignments of `BreakpointsData`), flagged when half or more of the range has a depth of 2 or more in `m2m`: on either genome for the inverted ranges; on the query genome for the moved ranges, as the sequence search looked for their copies in the target genome.

| | n | Copy found by the sequence searches (%) | Flagged with `m2m` (%) | Same answer (%) |
|---|---|---|---|---|
| Inverted ranges, Oki_Osa | 965 | 3.9 | 2.9 | 98.5 |
| Moved ranges of `Tra`, Oki_Kum | 1,580 | 86.7 | 86.7 | 90.1 |
| Moved ranges of `Tra`, Oki_Osa | 605 | 17.4 | 12.2 | 88.6 |

Tables: `inverted_ranges_with_m2o_flags.tsv`, `transpositions_with_m2o_flags.tsv`. An inverted range whose other-strand copy lies within 10 kb of the kept copy, the pattern of an inverted duplication read as an inversion: 1 of 137 inversions in `Oki_Kum`, 0 of 942 in `Oki_Osa`.

### Alignments that receive many alignments

One-to-one alignments by their depth in `m2o` (target genome):

| | Oki_Kum | Half or more in annotated repeats (%) | Oki_Osa | Half or more in annotated repeats (%) |
|---|---|---|---|---|
| All | 16,514 | 17.5 | 30,714 | 0.7 |
| Depth 1.5 or more | 1,864 | 58.1 | 762 | 8.3 |
| Depth 2 or more | 1,113 | 65.3 | 310 | 10.3 |
| Depth 5 or more | 81 | 81.5 | 10 | 50.0 |
| Depth 10 or more | 4 | 75.0 | 0 | |

Bases of the target genome by depth in `m2m` (`target_depth_classes_annotation.tsv`): within a lineage, 0.75 Mb have a depth of 10 or more, 92 % of them annotated repeats; 10.9 Mb a depth of 2 to 9, 48 % repeats and 23 % coding. Between lineages 2.95 Mb have a depth of 2 to 9, 17 % repeats and 61 % coding.

### Segments with extra copies

Target ranges of the dropped alignments whose other copy is kept, merged into segments (`duplicated_segments_summary.tsv`, `extra_copies_query_genome.tsv.gz`):

| | Oki_Kum | Oki_Osa |
|---|---|---|
| Segments of the target genome with extra copies in the query genome | 5,285 | 1,287 |
| Bases (Mb) | 2.59 | 0.83 |
| Median width | 244 | 379 |
| One extra copy / 2 to 4 / 5 or more | 3,596 / 1,419 / 270 | 1,033 / 223 / 31 |
| All extra copies within 10 kb of the kept one | 332 | 73 |
| Half or more in annotated repeats (%) | 49.6 | 6.8 |
| Half or more coding (%) | 21.3 | 66.4 |
| Extra copies in the target genome: alignments, `o2m` / exchanged run | 4,276 / 7,862 | 1,310 / 2,051 |
| – bases (Mb): `o2m` / exchanged run / common | 2.42 / 3.39 / 2.14 | 1.07 / 1.51 / 0.93 |

The exchanged run finds more than `o2m` because its `m2o` is not filtered on `mismap`, while `o2m` is (1e-5).

### Unaligned regions

Classes of `wholeGenomeClassification()` on the target genome, percentage of their bases aligned in each relation (`target_region_classes_depth.tsv`):

| | Bases (Mb) | `m2o` | `o2m` | `m2m` | `m2m`, depth 2 or more |
|---|---|---|---|---|---|
| Oki_Kum, breakpoint regions | 5.27 | 12.2 | 50.7 | 64.9 | 37.3 |
| Oki_Kum, bridge regions | 5.09 | 11.9 | 36.8 | 50.3 | 34.7 |
| Oki_Osa, breakpoint regions | 19.98 | 3.8 | 8.5 | 11.5 | 4.4 |
| Oki_Osa, bridge regions | 13.46 | 1.8 | 2.8 | 4.6 | 1.7 |

Of the target genome, 7.0 % has no alignment at all in `m2m` against the genome of the same lineage (16.5 % unaligned in `o2o`), and 48.5 % against the other lineage (52.8 %).

## What other tools report, and where it is here

| Information | Reported by | Here |
|---|---|---|
| Duplications, with the place and strand of the copies | SyRI (duplications), SVIM-asm (tandem and interspersed duplications), NucDiff (duplication, tandem duplication) | `droppedAlignments(m2o, o2o)`: `covered`, `kept`, `qdist`, `inverted` |
| Copy number | SyRI (copy-number variants and tandem repeats between consecutive alignments), SVMU (duplication where two alignment clusters overlap on the reference) | depth in `m2o` (more copies in the query genome) and in `o2m` or the exchanged run (more in the target genome) |
| Query bases used several times, inversions with local duplication | nets (`qDup` field of the UCSC net format; Kent 2003) | `alignmentDepth(sv, o2m)$qdepth`, `alignmentDepth(sv, m2o)$tdepth` |
| Unaligned regions | SyRI | depth 0 in `m2m`: `alignmentDepth(bridgeRegions(gb), m2m)` |
| Collapsed repeats, collapsed tandem repeats | NucDiff | dropped alignments with a small `qdist` on the same strand |

Not covered: highly diverged regions and local variation (SNPs, indels) as SyRI reports them; tandem repeats as such; copies within one genome, which are seen only through the other genome.

## For the pipeline

- The default run does not publish `m2o` (`publishDir` disabled for `ALIGNMENT_LASTAL_M2O`). With `--m2m`, `m2m`, `m2o` and `o2m` are published; that `m2o` is filtered on `mismap` (24,592 alignments instead of 31,304 in `Oki_Kum`), and the `o2o` of that path is not the default one: 0.37 % (`Oki_Kum`) and 0.22 % (`Oki_Osa`) more target bases, 8 kb and 0.9 kb fewer.
- A configuration that publishes the default `m2o` would give the depth and the dropped alignments without the cost of `m2m`. Not tested here:

  ```groovy
  process {
      withName: 'ALIGNMENT_LASTAL_M2O' {
          publishDir = [ path: { "${params.outdir}/alignment" }, mode: params.publish_dir_mode ]
      }
  }
  ```
- In an all-versus-all design the exchanged run gives the copies on the target genome, so `o2m` is not needed.
- `m2m` here: 20 s per pair, 210 MB of MAF within a lineage and 88 MB between. Its cost on large genomes was not measured.

## Limits

- One clade, two pairs of genomes, one target genome; LAST 1542.
- Depth in `m2o` is not the size of a repeat family: it counts the regions whose best match is the range. Depth in `m2m` depends on the alignment threshold.
- A mean depth hides partial copies: 1.5 can be a full second copy over half of the range.
- `droppedAlignments()` does not report alignments that were only shortened (0.6 and 0.2 Mb of the query genome).
- `mismap` is not read from MAF files by `load_genomic_breaks()`.
- The names of the functions and of their columns are provisional; no vignette.

## Files

In this directory:

- `depth_by_relation.tsv`, `m2o_reduction_summary.tsv`: computed from the LAST tabular files, outside the package.
- `target_region_classes_depth.tsv`, `target_depth_classes_annotation.tsv`, `duplicated_segments_summary.tsv`: computed with the package.
- `scripts/`: `m2o_align.sh`, `m2m_align.sh`, `lib.R`, `01_depth.R` to `06_copies.R`, and the three helper scripts of the earlier investigation of neighbouring inversions that they source (`gbsetup.R`, `bp_common.R`, `oik_common.R`).  Order in `scripts/README.md`.

Not kept here, for their size (0.2 to 4.2 MB): `m2o_alignments_classified.tsv.gz`, `dropped_alignments.tsv.gz`, `extra_copies_query_genome.tsv.gz`, `structural_variants_depth.tsv`, `inverted_ranges_with_m2o_flags.tsv` and `transpositions_with_m2o_flags.tsv`.  The scripts write them again from the alignments, which the two alignment scripts make in about one minute per pair, and, for the last two, from the tables of the earlier report on neighbouring inversions.
