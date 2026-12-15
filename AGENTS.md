# AGENTS.md — Orientation for GenomicBreaks

This file orients contributors and AI coding sessions working on
`GenomicBreaks`. For a detailed review of known engineering gaps, see
[`CODE_REVIEW.md`](CODE_REVIEW.md).

## Status / urgency

**There is no official public release of this package yet.** Consequently, the
engineering issues recorded in `docs/code_review.md` (license placeholder,
missing CI, unpinned dependencies, etc.) are **low urgency**: fix them
opportunistically, not as blockers. Do not let them stall feature work.

The detailed reusability/code-review notes are in `CODE_REVIEW.md` (repo root),
not `docs/code_review.md`.

## Commit Messages

When creating commits, include the line `AI-generated: yes` in the commit
message body (not the subject line).

## Pushed history

Do not rewrite commits that are already pushed (no amend, rebase or force
push).  Add the changes requested in review as new commits on the branch:
other contributors value a history that shows which parts were generated and
which came from human review.

## What this package is

An R package built on the **Bioconductor** ecosystem (but not part of it) for
analysing **pairwise whole-genome alignments** where evolution has scrambled
gene order. It loads alignments (GFF3 / MAF), coalesces colinear fragments,
finds structural variants (inversions, transpositions, twin, double and triple
inversions) by pattern matching, computes synteny and nucleotide-distance
metrics, and plots macrosynteny / Oxford / pair-of-chromosome figures.

## Core data model

- `GBreaks` is an S4 class wrapping `GenomicRanges::GRanges`
  (`R/GenomicBreaks.R:22`).
- Main ranges = **target** genome coordinates.
- `query` metadata column (a `GRanges`) = **query** genome coordinates.
- Strand is carried on the target ranges; query ranges stay on the plus strand
  by convention.

## Repository layout

| Path | Contents |
|------|----------|
| `R/` | R source, one topic per file (see `Collate:` in `DESCRIPTION`). |
| `src/` | Rcpp C++ MAF reader (`readMaf.cpp`) + `RcppExports.cpp`; partly from LAST (GPLv3+). |
| `data/` | Lazy-loaded example datasets (`example*` objects). |
| `data-raw/` | Scripts that regenerate `data/`, some `inst/extdata/` files, and `R/sysdata.rda` (`StructuralVariantPatterns.R`, which enumerates the patterns of structural variants and the inversions of each pattern). |
| `inst/extdata/` | Small fixture files (GFF3, MAF, train) used by examples, and `simulatedRearrangements.rds` (200 simulated genome pairs stored as permutation vectors; see `?simulateRearrangements`). |
| `inst/CITATION` | Published-paper citation. |
| `inst/scripts/monkey_screen/` | Python code of the screen that selected the monkey indices (`?monkey_indices`). A record: nothing in the package runs it. Described in `vignettes/MonkeyIndices.Rmd`, which reads the two `MonkeyIndices_*.tsv` tables kept next to it. |
| `man/` | roxygen-generated `.Rd` (do not edit by hand). |
| `vignettes/` | Long-form documentation (`*.Rmd`). |
| `CODE_REVIEW.md` | Reusability/code-review study. Excluded from the build. |

## Build / check / document

Generated artefacts (`man/`, `NAMESPACE`, `src/RcppExports.cpp`) are produced by
roxygen2/Rcpp — **edit the source, then regenerate**, never edit by hand.

```sh
R -e 'devtools::document()'      # regenerate man/ + NAMESPACE from roxygen
R -e 'devtools::load_all()'      # load for interactive work (compiles src/)
R CMD build .                    # build the source tarball
R CMD check GenomicBreaks_*.tar.gz   # full package check
R -e 'pkgdown::build_site()'     # rebuild the documentation site
```

Building the MAF reader requires a C++ toolchain (Rcpp). System prerequisites
for a clean environment are listed in `Singularity.def`.

GitHub Actions currently only builds/deploys the pkgdown site
(`.github/workflows/pkgdown.yaml`). It does not run `R CMD check`.

## Conventions

- **roxygen2 in markdown mode** (`Config/roxygen2`, `DESCRIPTION` `Roxygen:`).
  Document above each function; regenerate with `devtools::document()`.
- **`@family` / `@concept` tags matter**: the pkgdown reference index is grouped
  by them (`_pkgdown.yml`). Keep them on new exported functions.
- **`@author` of functions written by an AI model**: when a model wrote most
  of a function and the developer only made small corrections, write
  `@author <model>, prompted by <developer>`, for example
  `@author Claude Opus 5.5 (Anthropic), prompted by Charles Plessy`.  In other
  cases (shared work, code not reviewed, changes to a function written by
  someone else), ask the developer.  The developers understand that AI
  agents are not authors in the strict sense: `@author` is used only to
  signal agentic work, and this documentation will be updated once better
  standards for signalling it are available.
- **S4 classes/methods** via `methods::setClass`/`setGeneric`/`setMethod`.
- **Bioconductor features and classes** are used as long as they do not
  significantly reduce speed and readability: keep data in the `GBreaks`
  object and use accessors (`start()`, `width()`, `strand()`, `seqnames()`)
  and functions such as `distance()`, rather than plain vectors copied out of
  the object.  This also holds for intermediate structures: a table with one
  row per range is a `DataFrame`, and per-range vectors are `List` columns
  (`IntegerList`, `FactorList`...), as in `windowLookAhead()`.  Prefer
  element-wise `List` operations, which are easier to audit (`heads()`,
  `tails()`, `order()`, `which()`, `duplicated()`, `unique()`, `lengths()`,
  `unstrsplit()`, and subsetting a `List` by a `List`), even though each
  costs 1 to 10 ms on small objects (decision of 2026-12; faster versions
  are recorded under "Generic matcher" below).  Pitfalls: `%in%` between two
  `List`s loops over the elements in R (0.8 s for 3000 elements);
  `x[lgl] <- value` with a `LogicalList` subscript recycles the values across
  elements and gives wrong results; `ifelse()` does not work on `List`s
  (work on the unlisted values, then `relist()`).
- **Recursive dispatch** (preferred style): a method for an object that
  contains other objects unwraps it, calls the same generic on each part,
  which dispatches again to the method of that part's class, and puts the
  results back into the object; the method of the innermost class does the
  computation.  For example, the `GBreaks` method of `reverse()` calls
  `reverse()` on the _target_ ranges or on the `query` column, which are
  `GRanges` objects.  Keep this pattern although each dispatch and each
  modification of an object costs time (validity checks).  Depart from it
  only when that cost is a deal breaker on real data, and explain why in a
  comment, as in the `GBreaks` method of `dist2next()` (#69).
- **Metadata columns**: read and create them with `gb$name` and
  `gb$name <- value`, rather than by manipulating the `mcols(gb)` DataFrame,
  unless this is cumbersome (for example, when the name of the column is in a
  variable).  Do not write accessor helpers for them: when a column is
  required, test for it directly (`"name" %in% colnames(mcols(gb))`); when a
  missing column (`NULL`) leads to an acceptable result, no test is needed.
  Exception: the `score` column has Bioconductor accessors; use `score(gb)`
  and `score(gb) <- value` when possible.
- **Semantic versioning** since 0.17.0; record every user-visible change in
  `NEWS.md`.  Bump the `Version:` in `DESCRIPTION` only when the current
  version is already released, that is, tagged (`git tag --list`); otherwise
  add the change to the section of the current version at the top of
  `NEWS.md`.
- **Experimental features** are exempt from semantic versioning: breaking
  them needs only a minor release (policy stated in `README.md`, section
  _Versioning_).  Mark a new function experimental with a `@note
  Experimental: ...` in its help page (wording as in `highlightRegions()`)
  and "experimental" in its `NEWS.md` entry; mark an argument or behaviour
  with "(experimental)" in its `@param` or section.  When the developer
  declares one stable, remove the mark and say so in `NEWS.md`.  Ask the
  developer before marking a change to an existing stable function
  experimental: that does not make breaking it a minor change.
- Keep roxygen `@examples` runnable on the bundled example data — they are
  currently a primary form of verification.

## Structural variants

### Conventions

- **Vocabulary** (decided with the user, 2026-12-10).  A _rearrangement_ is
  one operation, an inversion or a transposition, as in
  `simulateRearrangements()` and the rearrangement distances.  A
  _structural variant_ is what `findSVs()` reports: the difference that one
  to three rearrangements leave in a window.  A _pattern_ is the order and
  orientation of the ranges of a window, flanks included; the code gives it
  as a signed permutation read with the flanks on the plus strand, and it has
  two readings, one for each strand on which the flanks can be on the
  _query_ genome.  "Pattern" says that detection is pattern matching, and
  why a rearrangement that leaves no pattern (an inversion with a missing
  flank) is not found.  "Arrangement" (a k-permutation in combinatorics)
  is no longer used, and "event" only in `simulateRearrangements()`, where
  it means one rearrangement.
- **Structural variants are ranges, not flags.**  `findSVs()` returns one
  range per structural variant, located by its coordinates on both genomes,
  with the positions of its rearranged ranges in `gb` in the `index` column.
  The functions that flagged the first range of each pattern (the left flank
  of an inversion, the range before a moved range), and their `show*`,
  `filter*`, `remove*` and `flip*` helpers, were removed on 2026-12-10 (see
  "Removal of the flag functions" below), followed by
  `flagColinearAlignments()`, `filterColinearRegions()` and
  `flagLongShort()`.  `flagPairs()` was removed with them and restored the
  same day: it classifies the pairs of consecutive ranges, and reports the
  junctions that no structural variant explains.  Colinearity is its class
  `Col`: `colinearWithNext()` (`R/flagPairs.R`) reads it for
  `bridgeRegions()`, and `coalesce_contigs()` computes it inline.
- **The strand of _query_ ranges carries no information**: the orientation of
  an alignment is the strand of its _target_ range, and `swap()` sets the
  _query_ strand to `*`.  Adjacency tests on the _query_ must therefore use
  `ignore.strand = TRUE`.  `findSVs()`, `coalesce_contigs()`,
  `bridgeRegions()` and `GOC()` do.
- **Use `precedeZW()` and `followZW()`** (internal, in `R/dist2next.R`)
  instead of `GenomicRanges::precede()` and `follow()` for adjacency tests:
  the latter report a zero-width range as adjacent to itself.
- **Look-ahead coding pattern** (written once in `windowLookAhead()` and
  `nameWindows()`, `R/windowPatterns.R`; `transpositionPlaces()`,
  `R/transpositions.R`, still writes it out by hand, as below; in the
  matcher, the values of ranges `i` to `i + w - 1` are the row `i` of a
  `DataFrame` of `List` columns, built with
  `extractList(x, IRanges(seq_len(n), width = w))`):
  - `qnext0 <- precedeZW(gb$query) - seq_along(gb$query)` is the offset, in
    _target_ order, of the range that range `i` immediately precedes on the
    _query_; `qnextK <- c(tail(qnext0, -K), NA, ...)` is the same for range
    `i + K`, and `strandK` is built the same way from `strand(gb)`.
  - A pattern is an `&` chain of `qnextK == value` and `strandK == "+"` or
    `"-"` tests, piped to `sapply(isTRUE)` to turn `NA` into `FALSE`.
  - The expected `qnext` values of a pattern are
    `precede(IPos(r)) - seq_along(r)`, where `r` is the _query_ rank of each
    range in _target_ order.  The `NA` value (last range in _query_ order) is
    not tested.  Write this line as a comment above each pattern.
  - All ranges of a pattern must be on one _target_ sequence; the _query_
    adjacencies already imply one _query_ sequence.
- **Generic matcher** (internal, `R/windowPatterns.R`): a _pattern_ is
  given as the signed permutation of a window read with its flanks on the
  plus strand (for instance `c(1, 4, -2, -3, 5)` for `X b c A Y`).  `windowPatterns(gb, widths, tol)` names the pattern
  of every window of the given widths in one pass (a `DataFrame` with one
  column per width, `NA` when the window is not one block on the _query_):
  in _query_ order (`qrank`), each range of a named window is immediately
  followed by the next one (`qnext`).  The name is the code of the window:
  `windowSVs()` (`R/findSVs.R`) looks the names up among the readings of
  the patterns (`patternReadings()`), from the tables `inversionPatterns`,
  `twinInversionPatterns` and `doubleInversionPatterns`, written by hand in
  `R/structuralVariantPatterns.R`, and `tripleInversionPatterns`, generated
  (internal data in `R/sysdata.rda` since 2026-12-11);
  `structuralVariantPatterns()` exports them.  The tests compare the names of
  all windows with `bruteWindowNames()` (test helper), which implements the
  definition with sorted _query_ ranks instead of `precede()`, on one object
  combining examples, simulations and all signed permutations of 4 and 5
  ranges (`combineObjects()`, `concatenatePatterns()`).  `oneBlockWindows()`
  is the block test without strands; `coalesce_contigs()` uses windows of 2
  ranges (tested with `bruteCoalesce()`), and `classifyPairs()` classifies
  them for `flagPairs()` and `bridgeRegions()`.  Each call costs
  about 0.1 s on small objects: test many cases in one object rather than one
  call per case.  Use the matcher for new patterns.  Transpositions do not fit:
  a moved segment can have any length and move over any distance, so it is
  not a window of fixed length (see `transpositionPlaces()`).
  Faster versions, if speed becomes a concern (measured 2026-12, four tables
  on 30,376 ranges and on one object of 6 ranges): the current `List` version
  takes 0.7 s and 0.35 s in one call, and 0.11 to 0.17 s per table on the
  small object.  Commit 8bfaaec matched one table at a time, comparing the
  unlisted look-ahead values with each pattern and summarising each
  window with `colSums()` on a matrix of `w` rows: 0.9 to 1.1 s and 0.16 s
  for the four tables, 0.04 to 0.05 s per table on the small object.  A
  prototype (not committed) computed the same names on matrices (one
  look-ahead of the largest width, `rowSums()` checks, following `qnext` with
  matrix indexing): 0.19 s and 0.04 s.  Another one encoded each window as a
  number (per position: successor position times 3 plus a strand code, in
  base `3 * (w + 1)`) and matched it with `match()`: 0.16 s and 0.05 s,
  exact as doubles up to `w = 10`.

### Plan (agreed 2026-10-23)

1. Fix the defects of the existing flagging functions with direct patches,
   one commit per issue.
2. Then replace the hand-written patterns by a table generated by enumeration,
   matched by one function (compare `allPossiblePairClasses`, formerly in
   `R/flagPairs.R`).  For `k` central ranges between two flanks that did not
   move relative to each other, enumerate all signed permutations, keep those
   whose internal junctions are all breakpoints (coalesced input), and record
   for each its `qnextK`/`strandK` pattern, number of breakpoints `b`, minimal
   number of rearrangements `d` and breakpoint reuse rate `2d/b` (Pevzner and
   Tesler 2003).  Each pattern then gets exactly one label.
   In progress (2026-12): the inversion functions use one matcher (see
   "Generic matcher" above), which names all windows of several widths in
   one pass, so that one call can match all the tables.  Still to do: the
   tables of inversions, twin and double inversions are written by hand, not
   taken from the enumeration; `flagAll()` still calls the functions one by
   one with `stopifnot()` checks, instead of matching one table ordered by
   number of rearrangements, so that each window gets the most parsimonious label;
   and the `show*`, `filter*` and `remove*` helpers could become generic,
   since the window length is known from the pattern.
   Superseded (2026-12-10): `findSVs()` matches all the tables in one pass,
   and the flag functions, `flagAll()` and the helpers were removed.
   Done (2026-12): `coalesce_contigs()` uses the matcher: colinear pairs are
   the windows of 2 ranges named `X Y` or `y x` (or, in unstranded objects,
   that are one block on the _query_ in either order), and each run of
   colinear ranges becomes `range()` of its ranges on each genome, split by
   run.  This replaced the extension and `reduce()` steps, which merged the
   two genomes separately and then paired the results by position, the order
   restoration and the strand guess.  The outputs were identical on 201 test
   objects (stranded, unstranded and with mapped regions, with `tol` and
   `minwidth`), except where the old code failed (stranded _query_ ranges,
   ranges that overlap without being colinear).
   Done (2026-12): `flagPairs()` and `flagColinearAlignments()` classify the
   windows of 2 ranges by their names (`classifyPairs()`, `R/flagPairs.R`):
   `Col` for `X Y` and `y x`, `Inv` for `X y`, `x Y`, `y X` and `Y x`, `Flp`
   for `x y` and `Y X`, `Scr` when the two ranges are not one block on the
   _query_, `Bnd` for the last range of a _target_ sequence; a `*` range is
   read on each strand in turn (`Col` when one reading is, `NA` when the
   readings disagree otherwise).  Contrary to what was written here before,
   the old `flagColinearAlignments()` did not flag a `+` range followed on
   the _query_ by a `-` range: `dist2next()` returns `NA` between ranges on
   opposite strands.  Outputs (`flagPairs()`, `flagColinearAlignments()`,
   `GOC()`, `bridgeRegions()`, `flagAll()`) were identical on 165 test
   objects (stranded, unstranded, bridged); they differ with stranded _query_
   ranges, on `*` pairs where only the strand of the first range was used,
   and when _query_ ranges overlap, as the reverse order is now tested with
   `precede()` of the second range instead of `follow()` of the first.
   `GOC()` computes its own look-ahead values.  Both functions were removed
   on 2026-12-10, and `flagPairs()` was restored the same day with
   `classifyPairs()`; `colinearWithNext()` is its class `Col`.
3. Parsimony: **a translocation counts as one rearrangement**, like an
   inversion.  A pattern explained by fewer rearrangements with a translocation must not be
   labelled as several inversions.  Which moves count as one translocation
   (one range or a segment, inverted or not) is still to be decided.
4. First enumeration (3 central ranges, inversions only, breadth-first
   search; lower case means minus strand, flanks on the plus strand): of the
   48 signed permutations, 25 have 4 breakpoints.  `b c A` and `C a b` need two
   overlapping inversions (`flagDoubleInversions()`); `a B c` is two separate
   inversions and `c B a` two nested ones (both found by `flagInversions()`);
   the other 21 need three inversions (reuse rate 1.5), and are flagged only
   as translocations (10) or not at all (11).  With 2 central ranges after
   coalescing: `a b` is a twin inversion, `b A` and `B a` need two inversions
   and `B A` three, and these three are flagged only as translocations.
   Triple inversions are to be revisited once translocations are included in
   the enumeration.
   Done (2026-12): `data-raw/StructuralVariantPatterns.R` enumerates
   windows of 3 to 5 central ranges with transpositions of a segment of any
   length (inverted or not) as one rearrangement, and `flagTripleInversions()`
   (now the type `Tpl` of `findSVs()`) flagged the 26 patterns that need
   three inversions, have no explanation by
   two rearrangements, do not split into independent rearrangements, and whose
   inversions are linked by partial overlaps (at least 2 crossing pairs) in
   every minimal scenario: 8 with 4 central ranges, 18 with 5, none with 3
   (each of those needing three inversions is also one inversion plus one
   transposition, except `a b c`, three separate inversions).  The script
   checks itself against published counts (Ernst et al. 2023 formulas for
   the reversal distance; the breakpoint-graph cycles also match the signed
   Hultman numbers, OEIS A189507).  Open choices: with a transposition
   weighing two (as a block interchange in the double-cut-and-join model),
   windows of 3 and 4 central ranges would tie; and the minimal scenarios
   are not required to keep common intervals together (20 of the 26
   patterns contain one), unlike "perfect sorting" (Bérard et al. 2007).
5. Done (2026-12): the `tbreaks` and `qbreaks` columns of `findSVs()` give
   the breakpoint regions of each structural variant on both genomes
   (`leftInversionGaps()` only returned the left one on the _target_ genome,
   and was removed).
6. The `show*`, `filter*` and `remove*` helpers must work well and
   consistently for all structural variants.  Superseded (2026-12-10):
   removed; `findSVs()` and `removeSVs()` work for all structural variants.

### Proposal: rationalising the flags (2026-12, superseded)

Outcome (2026-12-10): step A was done; `findSVs()` realised C in another form
(see below), and the flag functions of the table below were removed,
`flagPairs()` and `flagColinearAlignments()` included.  The proposal is kept
as a record.

Breaking changes to the flags are acceptable (few applications use them
directly, and they can be upgraded).  State after the work of 2026-12:

| Function | Column | Type | Set on |
|---|---|---|---|
| `flagPairs()` | `pairs` | factor: `Col`, `Inv`, `Flp`, `Scr`, `Bnd` | every range, for the pair that it starts |
| `flagColinearAlignments()` | `colinear` | logical | first range of a `Col` pair |
| `flagInversions()` | `inv` | logical | `X` of `X a Y` |
| `flagTwinInversions()` | `twi` | `Rle` | left flank |
| `flagDoubleInversions()` | `Dbl` | `Rle` | left flank |
| `flagTripleInversions()` | `Tpl` | `Rle` | left flank |
| `flagTranslocations()` | `tra`, `trs` | `Rle` | `U` of `U A V`, `X` of `X Y` |
| `flagAll()` | `flag` | character: `Col`, `Inv`, `Tra`, `Dbl`, `Twi` | as above |

Problems:

1. Three vocabularies: the column names, the labels of `flagAll()`, and the
   classes of `flagPairs()`, where `Inv` means a pair of ranges on opposite
   strands rather than an inversion triplet.
2. Four types: logical, `Rle`, factor and character.
3. One column per pattern, set on its first range: windows of different
   widths that start on the same range cannot be recorded together (hence
   the `stopifnot()` checks of `flagAll()`), and the flags depend on the row
   order (see the known issues below).
4. Different arguments (fixed by step A below): `flagColinearAlignments()`
   sorted its input and dropped the ranges narrower than `minwidth`; the
   other functions stop on unsorted input and keep all ranges.
   `flagPairs()`, `flagTranslocations()` and `flagAll()` had no `details`
   argument.
5. `show*`, `filter*`, `remove*` and `flip*` helpers exist for some patterns
   only, with different arguments, and each one finds the window from the
   offset of its flag.
6. All adjacency tests use `precede()`, except `flagTranslocations()`, which
   used `follow()` on the minus strand and did not ignore the _query_ strand
   (fixed by step A).

Proposal, in steps that can be adopted one by one:

A. Same arguments everywhere: `(gb, tol = Inf, details = FALSE)`; stop on
   unsorted input; never drop or reorder ranges (`minwidth` leaves
   `flagColinearAlignments()` and stays in `coalesce_contigs()`).
   `flagTranslocations()` uses `precede()` only and ignores the _query_
   strand.  Done (2026-12, agreed): `details` gives the window name
   (`pairsPattern`, `flagPattern`) or the index of the moved range
   (`traPayload`, `trsPayload`); `bridgeRegions()` sorts its input itself.
B. One vocabulary and one type for per-range flags: lower-case logical
   columns `col`, `inv`, `twi`, `dbl`, `tpl`, `tra`, `trs` (plain logical
   vectors subset directly; `Rle` needs `decode()`, as in `flagAll()`), and
   the same labels in title case (`Col`, `Inv`...) for `flagAll()`.
   `flagPairs()` keeps its classes, which are aggregated across objects, or
   renames its `Inv` (for instance `Opp`) to remove the clash.
C. Structural variants as data: one function (name to decide, for instance
   `findPatterns(gb, tol)`) returns one row per detected window, as a
   `GRanges` on the _target_ genome (from the start of the first range to
   the end of the last one) with metadata columns `query` (the same span on
   the _query_ genome), `first` and `width` (the window in `gb`), `name`
   (`X b c A Y`), `type` (`Col`, `Inv`, `Twi`, `Dbl`, `Tpl`, `Tra`, `Trs`)
   and `rearrangements` (0 to 3).  It is built on `windowPatterns()` and
   matches all tables in one pass.  Coordinates make the rows independent of the
   row order of `gb`: they can be overlapped with a transformed object, and
   swapped by exchanging the two spans.  Overlapping windows are resolved by
   `rearrangements` (parsimony) instead of `stopifnot()`.  The per-range flags become
   views of this table, and one set of generic helpers subsets `gb` by
   `first` and `width`.  Translocations give rows of type `Tra` (payload
   region) and `Trs` (site) with a `payload` column, so that pairing them is
   a join.
D. Position of the per-range flags: keep the left flank, or flag the
   rearranged central ranges (`A` in `X a Y`), which users expect and which
   does not depend on the flanks being coalesced.  With C, both views can
   be offered.
E. One rule for `*` ranges, stated once: a `*` range is read on each strand
   in turn; patterns that need a difference of strand (inversions) never
   involve `*` ranges; colinearity holds when one reading is colinear;
   ambiguous cases are `NA`, as in `flagPairs()`.
F. `flagAll()` rebuilt on C: one call, one factor column with the most
   parsimonious label of each range, including `Tpl` and `Flp`.

Suggested order: A, then C with the column views of B, then F.  D is a
decision to make before writing the views of C.  `findSVs()` (see below)
realises C in another form: structural variants located by their
coordinates and named with the canonical names, rather than windows located by `first` and
`width`.

### Structural variants as ranges (2026-12-10, in the package for review)

Input from the user (2026-12-10) on steps B and C above:

- Short names: the type and the central letters, `X a Y` -> `Inv a`, `y A x`
  -> `Inv A`.  Letters rather than signed numbers (`Inv -2`), whose minus
  signs shift the letters when results are read by eye.
- Perhaps no flag columns at all, and fewer functions for SV detection.
- Later, iterate: detect, remove the SVs found (transpositions included),
  and detect again, to reveal larger SVs.  The SVs then form `GBreaks`
  objects that are not one-to-one: their ranges can overlap.
- When extracting an SV, what matters is where the DNA breakpoints can be,
  between the flanks and the rearranged ranges, robustly to regions of width
  zero (valid: some regions flanked by identical repeats flip on
  themselves).  One range per SV is enough, with the breakpoint regions in
  metadata columns.  Related: the trio-inversion pipeline of the Scrambling
  project computes these regions itself because `leftInversionGaps()` drops
  those of width zero, and `plessy_nf_GenomicBreaks` reports the width of
  the left flanks as the width of inversions, because `flagAll()` flags the
  left flank.

A prototype (`sv_prototype.R`, sent to the user) compared two naming
schemes.  In the user's scheme (upper case on the plus strand of the _query_
genome), a range moved without inversion between minus-strand flanks and a
range moved and inverted between plus-strand flanks both read `Tra a`.  The
user then asked (2026-12-10) to add the functions to the branch for review,
with the canonical names, keeping the flag functions until the review (they
will be deleted later), and a vignette for end users that explains the
concept without performance details, but mentions R's vectorisation and
Bioconductor classes (`vignettes/FindingStructuralVariants.Rmd`).  The flag
functions were removed on the same day, at the user's request (see
"Removal of the flag functions" below).

Implementation (`R/findSVs.R`; tests in `tests/testthat/test-findSVs.R`):

- `findSVs(gb, tol)` binds two internal tables of structural variants,
  `DataFrame`s with one row each (`svTable()`): positions of the rearranged ranges (`first`, `last`),
  strand (of the flanks until 2026-12-11, of the rearranged ranges since:
  see "Strand of the structural variants" below), type, name, and the
  ranges on each side of each
  junction on each genome (`IntegerList` columns `tfrom`, `tto`, `qfrom`,
  `qto`).  `windowSVs()` looks the names of `windowPatterns()`
  (widths 3 to 7, one pass) up in `patternReadings()`, the 60 readings of
  the 30 patterns of `structuralVariantPatterns()`.  `transpositionSVs()`
  builds on `transpositionPlaces()` (`R/transpositions.R`), which gives the
  position of the moved range on the `U` of each payload region and on the
  `X` of each site.
- Output: a `GBreaks` object with one range per structural variant, covering its
  rearranged ranges on each genome (`range()` of `extractList()`), on the
  strand of the flanks (on the strand of the rearranged ranges since
  2026-12-11).  Columns: `score` (the width on the _target_ genome,
  as in `coalesce_contigs()`; asked by the user on 2026-12-10, to sort the
  results), `type` (factor `Inv`, `Tra`, `Twi`, `Dbl`,
  `Tpl`; since the resolution of composite inversions, below, `Inv` and
  `Tra` only), `name` (the type and the pattern of the rearranged ranges, read in
  the direction of the flanks, in lower case when opposite to the flanks),
  `tbreaks` and `qbreaks` (`GRangesList` of `pgap()` between the two ranges
  of each junction, sorted along each genome), `index` (`IRanges` of the
  positions in `gb`; `ranges` is a reserved column name).  Empty results
  have the same columns.
- Swaps: after coalescing, a move of one range over a colinear segment is a
  swap of two neighbours (_target_ `X A B Y`, _query_ `X B A Y`), and
  `transpositionPlaces()` reports both ranges as moved, with the same
  junctions.  `transpositionSVs()` reports the smaller of the two as the
  moved range (see "Exchanged ranges" below), and merges the pairs of ranges
  of the same size into one structural variant,
  `Tra B A`, also at the end of a sequence, where one flank is missing.
  The prototype counted these twice.
- A moved range seen at both places, with the flanks of its payload region
  and of its site on opposite strands (another rearrangement inverted one
  of the two contexts, or the places are on sequences aligned in opposite
  orientations): the orientation of the move is undetermined, so the
  structural variant was on the `*` strand (on the strand of its moved
  range since 2026-12-11); it is named `Tra Aa` (it was `NA`
  until 2026-12-10, see "Name of the transpositions between opposite
  strands" below).  Taking one of the two
  contexts made the results depend on which genome is the _target_.
- `removeSVs(gb, sv, tol)` checks that `sv` comes from `findSVs(gb)` (an
  `index` column whose positions match the starts of the structural
  variants), removes
  the rearranged ranges, and runs `coalesce_contigs(tol = tol)`.
- `iterateSVs(gb, tol, maxIterations = 10, scales = c(0, 250, 500, 1000,
  2000, 4000, 8000))` (default scales since 2026-12-11) coalesces `gb`
  first, then alternates both; it warns when structural variants remain after
  `maxIterations`, drops
  `index`, adds `iteration` and `scale`, and keeps the remaining object in
  `metadata(x)$remaining` (see "Scales in `iterateSVs()`" below).
- Tests: brute-force definitions of the spans and of the gaps
  (`bruteWindowSV()`, `bruteGap()`), the 30 patterns in both readings
  with jittered gaps and with gaps of width zero, transpositions in all
  configurations, symmetry under `swap()` and agreement with the places
  found by `transpositionPlaces()` on the 200 stored simulations (combined
  in one object, as they share no sequence), _query_ strand, `tol`, `*`
  ranges, empty results, iteration.
- On the 200 stored simulations (one object of 2,800 ranges, 3.8 s): 1 to 3
  iterations (none in 30); 39 `Inv`, 258 `Tra` (90 `Tra A`, 113 `Tra a`, 43
  `Tra B A`, 12 `NA`; the prototype counted 301; counts from before the rule
  on exchanged ranges), 3 `Twi`, 2 `Dbl`, 1 `Tpl`;
  structural variants overlap in 19 simulations.  126 simulations are explained (only
  sequence ends, or junctions between _query_ sequences, remain): 42 of 47
  with one simulated rearrangement, 37 of 55 with two, 30 of 53 with three,
  17 of 45 with four.  When explained, the cost of the structural variants
  found (1 for `Inv` and `Tra`, 2 for `Twi` and `Dbl`, 3 for `Tpl`) equals
  the number of simulated rearrangements in 92, is higher in 5 and lower in 29 (prototype: 68, 34 and 24).
- Speed: about 0.5 s per call on small objects (`windowPatterns()` 0.3 s,
  `coalesce_contigs()` 0.2 s, mostly the cost of `List` operations).
  Objects that share no sequence are processed faster in one combined object.

Open decisions: how to choose between overlapping structural variants of
one iteration (all are reported, and `removeSVs()` removes all their
ranges); structural variants at sequence ends (inversions next to an end
have no pattern and are not found); the
breakpoint region of two ranges that overlap, which `pgap()` gives as a
range of width zero after the end of the first one (this does not happen in
one-to-one alignments; the overlap itself could be used instead).

### Removal of the flag functions (2026-12-10)

At the user's request, the functions made redundant by `findSVs()` were
removed: `flagInversions()`, `flagDoubleInversions()`,
`flagTwinInversions()`, `flagTripleInversions()`, `flagTranslocations()`,
`flagAll()`, `showInversions()`, `showTranslocations()`,
`filterInversions()`, `filterDoubleInversions()`, `filterTranslocations()`,
`removeInversions()`, `removeDoubleInversions()`, `removeTranslocations()`,
`flipInversions()` and `leftInversionGaps()`.

- `structuralVariantPatterns()` (exported, `R/structuralVariantPatterns.R`)
  lists the 30 window patterns, and carries the help text of the removed
  pages on the definitions of `Twi`, `Dbl` and `Tpl` and on the enumeration.
- `transpositionPlaces()` (internal, `R/transpositions.R`) replaces
  `flagTranslocations(details = TRUE)`.  `R/flagPatterns.R` became
  `R/windowPatterns.R`, without `flagPatterns()`.
- The tests of the removed functions were ported to `findSVs()`,
  `transpositionPlaces()` and `structuralVariantPatterns()`
  (`test-structuralVariantPatterns.R`, `test-transpositions.R`).
- `inv2UCSCData()` uses `findSVs()`.  The _Count Features_ template
  (`inst/rmarkdown/templates/countFeatures`, removed on 2026-12-11: see
  "Templates removed") uses `findSVs()`: its
  `inverted_width_target` and `translocated_width_target` statistics were the
  widths of the left flanks, and are now those of the rearranged ranges.
- (Updated 2026-12-11: the template now calls `iterateSVs()`, see
  _Decisions on the remaining questions_.)
- `plessy_nf_GenomicBreaks` calls `flagAll()`, but pins the 0.24.0
  container: when it upgrades, it should replace `flagAll()` and
  `coa$flag == "Inv"` by `findSVs()` and `sv$type == "Inv"`, as in the
  template.  The trio-inversion scripts of the Scrambling project
  (`scripts/findTrioInversions.R`) call `flagInversions()`: with this
  version, they need `findSVs()`, whose `tbreaks` and `qbreaks` keep the
  breakpoint regions of width zero.

Later the same day, the user asked to remove `flagPairs()`,
`flagColinearAlignments()` and `flagLongShort()` too.

- `filterColinearRegions()` was removed with them: it only subset the
  output of `flagColinearAlignments()`.
- `bridgeRegions()` used both: it now calls the internal
  `colinearWithNext()` (`R/windowPatterns.R`), the colinearity test of the
  removed `classifyPairs()` without the classes.  Its output was identical
  to that of the previous version on 409 objects (examples, simulations,
  unstranded, coalesced and bridged ones, empty and single-range objects).
- `flagLongShort()` transferred an annotation of chromosome arms;
  `findOverlaps(gb, annot, select = "first")` does it (vignette
  _GenomicBreaks_).  Its labels were wrong when the ranges reached the arms
  in another order than that of the annotation: `factor()` of the hit
  indices took the labels in order of appearance.
- The tests of the pair classes of `flagPairs()` were ported to
  `colinearWithNext()` (`test-colinearity.R`, which also checks
  `bridgeRegions()` against a brute-force definition) and to the windows of
  two ranges of `windowPatterns()` (`test-windowPatterns.R`).
- `flagPairs()` was restored later the same day (see "Pair classes of what
  remains" below).

### Views and bridge regions (2026-12-10)

- `zoomOn(gb, region, expand)` (`R/zoomOn.R`) answers the user's request for
  an easy way to look at a structural variant: it crops `gb` to the rectangle
  made by the _target_ range and the `query` range of one `GBreaks` range,
  each extended by `expand` times its width, and cuts the alignments at its
  borders, in proportion on both genomes, so that the plot functions show
  the region only.  An alignment must have a part in the region on both
  genomes: the result holds one pair of sequences, which `plotApairOfChrs()`
  and `makeOxfordPlots()` take without further arguments.  Consequence: the
  flanks of a transposition, which are
  elsewhere on one genome, are not shown unless the two places are close.
  `slidingWindow()` has its own cutting code (_target_ side only), left
  unchanged.  Not done: `makeOxfordPlots()` shows no coordinates on a zoomed
  object (its axes only mark sequence boundaries).
- `bridgeRegions()` computes its regions with `pgap()` between the two
  ranges of each colinear pair, like the breakpoint regions of `findSVs()`,
  instead of `cleanGaps()` on each run of colinear ranges.  The output is
  the same on stranded objects (359 test objects, and one real alignment of
  15,086 ranges: 175 s before, 0.5 s after).  It differs, and is now right,
  where the old code paired the gaps of the two genomes by sorting them:
  runs of `*` ranges in reverse order on the _query_ genome, and minus-strand
  runs that contain `*` ranges (50 test objects).  An object without bridge
  region gives an empty object with the `query` column only, like the other
  results, instead of the columns of its input.

### Exploration: large inversions in a real alignment (2026-12-10)

The user gave a one-to-one alignment (LAST, MAF; 15,086 alignments; the
_target_ genome has 5 chromosome-scale sequences, the _query_ genome is 51
contigs of KUM-M3) and asked how to detect the largest inversions seen on its
Oxford plot with the iterative approach.  The computations are not in the
repository; the numbers below are from that session.

- `iterateSVs()` finds 2,044 structural variants in 9 iterations (132 `Inv`,
  1,909 `Tra`, 3 `Twi`; 8 s) and leaves 426 ranges.  Two inversions are
  100 kb or more (545 kb and 121 kb); three larger ones (1.02 Mb, 798 kb and
  752 kb) are missed.
- Cause: small alignments that match no pattern keep the pieces of an
  inverted segment, or its flanks, apart.  The patterns of transpositions
  explain one range between two ranges that are colinear without it, or one
  range between two neighbours.  Two ranges from elsewhere in the same gap,
  or one in the gap on each genome, block each other.  After the default
  iteration the three inversions were in 3, 6 and 2 pieces, with 7, 11 and 0
  other ranges between the pieces on the _target_ genome (153 bases to
  10 kb) and 0, 2 and 2 ranges from elsewhere in their span on the _query_
  genome.
- Prototype (`iterateSVsAtScales()`, a script sent to the user; since
  replaced by the `scales` argument of `iterateSVs()`, see below): when
  `iterateSVs()` has stopped, drop the remaining ranges that
  are narrower than a scale on either genome, coalesce, iterate again, then
  raise the scale; each structural variant records the scale at which it was
  found.  With the scales 0, 250, 500, 1000, 2000, 4000 and 8000: 2,132
  structural variants (28 s), among which five inversions of 100 kb or more,
  the three missed ones at the scales 500, 1000 and 4000.  The ladders
  (0, 1000, 10000), (0, 300, 3000, 30000) and (0, 10000) give the same five
  with the same coordinates.  Dropping before the first iteration is worse:
  coalescing then dropping the ranges under 10 kb gives the five with
  narrower coordinates, dropping the alignments under 10 kb first gives
  three, and coalescing then dropping under 100 kb gives none, as the
  inverted segments are in pieces.  Above 8 kb nothing more was found, and
  the ranges dropped are pieces of contigs.
- What no pattern explains (52 ranges remain after the scale 8000): strand
  switches whose other breakpoint is beyond the end of a contig (in
  contig_43_1, 531 kb on the minus strand next to 268 kb on the plus strand;
  the ends of contig_90_1 and contig_91_1), a region of five blocks at the
  start of XSR, a segment of 73 kb that is on chr2 in the _target_ genome and
  in PAR in the _query_ genome, cut in two by a contig boundary (a moved
  segment of two ranges), and contigs that join two chromosomes.  Whole
  contigs on the minus strand are not inversions: the orientation of a
  contig is arbitrary.
- Pair classes (the removed `flagPairs()`, run from the tree of 5326661): 244
  `Inv`, 35 `Flp` and 5,140 `Scr` on the coalesced object; 3 `Inv`, 1 `Flp`
  and 43 `Scr` on what remains after the scales.  The 3 `Inv` pairs are the
  three strand switches at contig ends above: the pair classes report the
  half patterns that `findSVs()` can not name.  History of `flagPairs()`:
  written by the user on 2021-11-09 (987d21a) to "exhaustively flag windows
  of 2 successive entries"; in `oist/LuscombeU_OikScrambling` it is called
  only in one unfinished chunk (`ColinearityInterruptors.Rmd`, copied in
  `RegionsOfInterest.Rmd`), which tabulates the classes of each pair of
  genomes and does not use the table.  The same vignette removes
  translocations and coalesces again (`coa2` objects), and
  `CoalescingCutoffs.Rmd` compares `minwidth` cutoffs applied before
  coalescing: earlier forms of the iteration and of the scales.
- Widths of `Tra`: a `Tra` says that a range and its neighbours are in
  another order on the two genomes, not which of them moved.  When two
  neighbours are exchanged and another range lies between them on the
  _query_ genome, they are not merged as `Tra B A`.  Either each is reported
  as moved (133 pairs at scale 0; in one of them, 147 kb next to 374 bases),
  or only the one that fits a pattern, which can be the large one: at the
  scale 500, a block of 800 kb is reported as moved between a range of
  102 kb and a range of 1.4 kb, when the range of 1.4 kb is the one out of
  place (a second small range hides its site).  Wide transpositions are to
  be read with care.  Proposed to the user: a rule on sizes, by which the
  smaller range of an exchange is the moved one (agreed and implemented, see
  "Exchanged ranges" below, which also corrects the description of the
  147-kb case).  Coalesced blocks also span
  large gaps: a `Tra` can be 62 kb wide on the _target_ genome and 1.2 kb on
  the _query_ genome.
- `NA` names: 364 of the 1,909 `Tra`, all on the `*` strand and all seen at
  both places, with flanks on opposite strands.  For 353 of them the two
  places are on different sequences of one of the genomes, where the
  relative orientation of the flanks is arbitrary (contigs).

Questions put to the user, who answered yes to the three: scales as an
argument of `iterateSVs()`; the smaller range of an exchange as the moved
one; `flagPairs()` restored as a report of the junctions that remain.  The
user also asked for a name for the transpositions seen at both places whose
name was `NA`, and for sanity checks on this alignment that the package data
do not allow (the alignment must not be added to the package data).

### Pair classes of what remains (2026-12-10)

`flagPairs()` is back, at the user's request, as a report of the junctions
that structural variants do not explain.

- Use: `flagPairs(metadata(sv)$remaining)`.  The remaining object is
  coalesced, so it has no `Col` pair (with the same `tol`); `Inv` is a change
  of strand between neighbours of both genomes (one breakpoint of an
  inversion whose other breakpoint is not seen), `Flp` an exchange of two
  neighbours without colinear flanks, `Scr` two ranges that are not
  neighbours on the _query_ genome, `Bnd` the last range of a sequence.
  No column is added to `remaining`: the classes are computed on request.
- Code: `R/flagPairs.R` as it was before its removal (`classifyPairs()`,
  `allPossiblePairClasses`, arguments `tol` and `details`).  There is one
  implementation of the classes: `colinearWithNext()` is now
  `classifyPairs(gb, tol)$pairs %in% "Col"`, with a guard for empty objects,
  on which `windowLookAhead()` fails.
- Families: "Colinearity functions" and "Structural variants".  The
  "Flagging functions" family is not restored.  pkgdown lists the function
  in both sections.
- Tests: `test-flagPairs.R` is restored, with the unstranded and zero-width
  cases in `test-strandless.R` and `test-zeroWidth.R`, and a test of the
  classes of what remains after `iterateSVs()`.

### Exchanged ranges: the smaller one is moved (2026-12-10)

Agreed with the user: of two exchanged ranges, the smaller one is reported as
the moved range.

- Definition (`largerOfExchanged()`, `R/findSVs.R`): two moved ranges are
  exchanged when each is a flank of a place of the other, the flanks of the
  places of a moved range being `U` and `V` of its payload region and `X` and
  `Y` of its site.  The two ranges are then neighbours on at least one
  genome.  A first version required neighbours on the _target_ genome; it was
  not symmetric: with _target_ `X A B Y` and _query_ `X B Z A Y`, `A` and `B`
  are flanks of the payload regions of each other, and in the swapped object
  of the sites of each other, where they are not neighbours on the _target_
  genome.
- A moved range is not reported when one of the ranges with which it is
  exchanged is smaller.  The size is the sum of the widths on the two
  genomes, so that swapping the genomes does not change the choice.  The
  smallest range of a chain of exchanged ranges is always reported, so each
  pass still reports a structural variant when there is a moved range.
- The reported range is named from its own places (`Tra A`, `Tra a`...); in
  a swap of two neighbours its junctions are those of the window `X A B Y`,
  as before.  The larger range stays, and is colinear with its flanks once
  the smaller one is removed.
- Ties: both ranges are reported, as one structural variant `Tra B A` when
  they are neighbours on both genomes.  The blocks of the simulations and of
  the examples all have the same width, so `Tra B A` is still what the
  uncoalesced examples give; real alignments have no ties (none in the
  alignment explored above).
- Effect on that alignment: default call, 2,044 structural variants before
  and 1,999 after (1,909 and 1,864 `Tra`; the 31 `Tra B A` are now the
  smaller range of each pair); `Tra` of 10 kb or more, 45 before and 40
  after.  With the scales 0 to 8000: 2,132 and 2,084 structural variants,
  `Tra` of 10 kb or more 51 and 42; the five inversions of 100 kb or more
  and the number of remaining ranges (52) are unchanged.
- What the rule does not do: a large range is still reported when the
  smaller range with which it is exchanged is not seen as moved.  The `Tra`
  of 147 kb at chr2:12364769 is seen at its site only, between a range of
  12 kb and one of 14 kb; it is exchanged with the range of 14 kb on the
  _query_ genome, but two small moved ranges (374 bases and 2.8 kb) lie
  between them on the _target_ genome, so the range of 14 kb matches no
  pattern in that pass, and the three moved ranges are reported together.
  The session record above called this case an exchange of neighbours; it is
  not one by the definition above.  The `Tra` of 800 kb in YSR is a similar
  case.  A possible extension: compare a moved range with the ranges between
  its two places (those that it moved over), and do not report it in a pass
  where it is larger than them and smaller structural variants are found
  among them.  Not implemented, not discussed with the user yet.  Measured
  on the passes of the seven scales: of 1,932 transpositions of one range,
  the ranges between the two places are known for 471 (site on the
  _target_ sequence of the moved range, or payload region on its _query_
  sequence); the moved range is larger than them for 13, of which 4 are
  10 kb or more (800 kb, 147 kb, 22 kb and 11 kb); other structural variants
  of the same pass lie among them for 2 of these 4 (147 kb and 22 kb), so
  the extension would change little here.  For the 800-kb case the two
  ranges between the places (4.1 kb together) are unexplained ranges that
  later scales drop.
- Tests: swaps of neighbours of different sizes on both strands and after
  swapping the genomes, exchanged ranges apart on one genome, chains, the
  size as the sum of both widths, and a brute-force version of the rule on
  the coalesced simulations (31 larger ranges not reported, 10 `Tra B A`).
- Follow-up, the same day.  Asked whether to hold back a moved range in
  such cases, the user answered: "Transpositions larger than transposons are
  suspicious but interesting.  But in doubt, I prefer be conservative."
  `largerThanCrossed()` (`R/findSVs.R`) therefore generalises the rule: a
  moved range that is larger than the ranges between its two places is not
  reported, whether or not other structural variants are found among them.
  The ranges between the places are those between the site and the moved
  range on the _target_ genome (site on the same sequence), and those
  between the moved range and the junction `U|V` on the _query_ genome
  (payload region on the same _query_ sequence); one genome is enough.  With
  one range between the places this is the rule on exchanged ranges, which
  is kept because it also covers exchanged ranges that have other ranges
  between them on the other genome.  Effect on the alignment: default call,
  1,999 structural variants before and 1,988 after, 426 and 452 remaining
  ranges; with the seven scales, 2,084 and 2,075 (147 and 150 inversions),
  52 and 51 remaining ranges; no `Tra` of 100 kb or more is left (the widest
  is 82 kb), and the five inversions of 100 kb or more are unchanged.  The
  14-kb range of the example above is now the reported one, and three
  ranges that were reported as moved and inverted (`Tra a`) are found as
  inversions once the short ranges next to them are removed.  A `Tra` seen
  at one place, or with places on different sequences, can not be compared
  and is still reported: 39 `Tra` of 10 kb or more remain.

### Name of the transpositions between opposite strands (2026-12-10)

The user asked why some names were `NA`, then asked for a name for this
class and for its explanation in the documentation.

- The class: transpositions seen at both places, with stranded flanks, on
  opposite strands at the payload region and at the site.  Read with the
  flanks of one place, the moved range is `A`; with those of the other, `a`.
  Name: `Tra Aa`, on the `*` strand as before (on the strand of the moved
  range since 2026-12-11).  A name with the two readings
  in a fixed order (payload region, then site) would change when the genomes
  are swapped.
- `NA` remains only when the moved range or its flanks are on the `*`
  strand: stranded objects give no structural variant without name (tested
  on the simulations).
- In the alignment explored above, 364 of the 1,864 `Tra` of the default
  call are `Tra Aa`.  With the scales 0 to 8000, 366 of 1,932; the
  breakpoint regions of 355 of them are on several sequences of one of the
  genomes, against 435 of the 1,566 `Tra A` and `Tra a`.  Documented: for a
  transposition between
  sequences, the three relative orientations that the name compares depend
  on how the sequences were oriented at assembly, so `Tra A`, `Tra a` and
  `Tra Aa` tell nothing on the move unless the sequences were oriented.
- Documented in `?findSVs` (Details, section _Transpositions_, section
  _Unstranded ranges_), in the vignette _Finding structural variants_ (types
  table, _Transpositions_ with an example and a plot, _Limitations_) and in
  NEWS.

### Sanity checks on a real alignment (2026-12-10)

The user asked for sanity checks that the package data do not allow, on the
alignment explored above, without adding it to the package data.  The
scripts ran outside the repository; 154 checks, all passing once the two
defects below were corrected.

- What this object has that the examples and the simulations have not:
  15,086 alignments on 5 _target_ and 51 _query_ sequences, 13,036 of them
  with different widths on the two genomes, 2,695 pairs adjacent on the
  _target_ genome and gaps of up to 51 kb inside structural variants,
  coordinates above 100,000, and thousands of pairs in one object.
- Definitions written out by brute force (the test helpers), on all
  alignments and on the coalesced object: `coalesce_contigs()` with five
  values of `tol`, the pair classes, the names of the windows of 2 to 7
  ranges (34,208 named windows on the alignments), the payload regions and
  sites, the bridge regions.
- Symmetries and invariances: `swap()`, reversal of the _query_ sequences, of
  the _target_ sequences and of both, shuffled alignments, other orders of
  sequence levels, shifted coordinates.  `findSVs()` and
  `iterateSVs(scales = )` give the same structural variants, iterations,
  scales, remaining and dropped ranges in every case.
- Invariants of `iterateSVs()` at seven scales: widths against scales, every
  alignment in a remaining range, a dropped range or a structural variant on
  both genomes, borders of all ranges on borders of alignments, nothing more
  to find and no colinear pair in what remains.  A dropped range can lie
  inside a later structural variant or a remaining range (38 alignments).
- Breakpoint regions of the first pass: from the end of a range to the start
  of another, overlapping none; 2/2 regions (_target_/_query_) for
  inversions, 3/3, 2/1 or 1/2 for transpositions; pair classes `Inv` on both
  sides of each inversion.
- The _target_ genome aligned to itself at the positions of the alignments:
  one range per sequence, no structural variant.  621 variants planted on
  segments of 2 to 6 alignments (inversions, exchanges of neighbours, moves
  to new sequences, inverted or not) are all found with their coordinates
  and breakpoint regions, and nothing else; 401 pairs of nested inversions
  are found in two iterations, the inner ones first.
- Unstranded versions (all alignments, or one in ten), and alignments
  together with their 9,662 bridge regions (1,395 of width zero on the
  _target_ genome, 1,351 on the _query_ genome): same coalesced ranges and
  structural variants with the bridge regions as without.
- Earlier code: the released version (2ef6dac) and the flag functions of
  0d237b3 give the same coalesced ranges, pair classes, `GOC()` values,
  classification of the genome and bridge regions, and their flags match the
  structural variants in each of the 21 passes of `iterateSVs()` at seven
  scales (147 inversions, 4 twin and 1 double inversion, 1,540 payload
  regions and 1,414 sites, 2,019 moved ranges, of which 87 are not reported,
  as the larger of two exchanged ranges).
- `zoomOn()`: 420 zooms on 70 structural variants (3,865 ranges returned, 94
  cut): within the region and within the ranges of the object on both
  genomes, same fractions on both genomes to the nearest base, nested,
  idempotent.
- `tol`: no breakpoint region wider than `tol`; places of transpositions
  with `tol` among those without.
- Timings: `coalesce_contigs()` 0.2 s, `flagPairs()` 0.3 s,
  `bridgeRegions()` 0.3 s, `findSVs()` on the coalesced object 0.7 s,
  `iterateSVs()` 8 s (24 s with seven scales).

Defects found:

- `classifyPairs()` compared the two readings of pairs with an unstranded
  range as sets (`plus %in% minus`): a pair took the class of its plus
  reading (`Inv` or `Flp`) when that name was the minus reading of any other
  pair, instead of `NA`.  26 pairs of the alignment with one range in ten
  unstranded; never seen on the small test objects.  Corrected (2d435f5);
  the corrected classes are those of the released version.  `Col`, and
  therefore `bridgeRegions()`, were not affected.
- The test helper `bruteGapRows()` wrote coordinates with `paste0()` after
  adding the number 1: 500000 is then written "5e+05".  The package code
  does not format coordinates in this way.  **In tests, add `1L`, not `1`,
  to coordinates that are written as text.**

Kept in the package: `tests/testthat/test-realAlignment.R` runs the checks
that hold for any one-to-one alignment (definitions, bridge regions,
symmetries, invariants of the scales, planted variants, `zoomOn()`).  The
tests are skipped unless the environment variable `GENOMICBREAKS_TEST_MAF`
gives the path of a file that `load_genomic_breaks()` reads; they take a few
minutes on this alignment.  The file is self-contained and can be removed
without touching anything else.

### Scales in `iterateSVs()` (2026-12-10)

`iterateSVs(gb, tol, maxIterations, scales = 0)` replaces the prototype.

- For each scale, in increasing order: drop the ranges that remain and are
  narrower than the scale on either genome, coalesce, then alternate
  `findSVs()` and `removeSVs()`.  `maxIterations` and the `iteration` column
  count from 1 at each scale.
- The `scale` column is always present (one structure for all calls), and
  `metadata(x)$dropped` is one `GBreaks` object with a `scale` column, empty
  when nothing was dropped.  `remaining` and `dropped` hold ranges of the
  coalesced object, not the original alignments.  (`dropped` was replaced
  on the same day by structural variants of type `Unx`, see "Unexplained
  structural variants" below.)
- A scale that drops nothing after a search that ended without structural
  variant is skipped, as the object did not change.  When `maxIterations`
  stopped the search of a scale, the next scale goes on with it.
- On the real alignment, `iterateSVs(gb, scales = c(0, 250, 500, 1000, 2000,
  4000, 8000))` gives the structural variants and the remaining object of the
  prototype (2,132 structural variants, 23 s), and the default call gives the
  2,044 structural variants found before the change.
- The tests compare with the definition (coalesce, drop, iterate at scale 0)
  on simulated objects whose ranges are narrowed at random, because the
  simulated blocks all have the same width.
- 2026-12-11: the default became the ladder above, marked experimental, and
  a range alone on its sequence on both genomes is no longer dropped (see
  "Default scales" below).

### Composite inversions resolved into simple inversions (2026-12-10)

Input from the user (2026-12-10): resolve the double and triple inversions
into 2 and 3 simple inversions in the output, which is closer to the
information wanted (where the inversion breakpoints are).

- Output of `findSVs()`: one row per simple inversion, for the twin
  inversions too.  `type` is `Inv` for all of them (levels of the factor:
  `svTypes`); the `name` is still the name of the pattern in which the
  inversion was found (`Inv a`, `Twi a b`, `Dbl b c A`, `Tpl ...`), so that
  `sub(" .*", "", sv$name)` gives the former types.  The rows of one window
  have the same strand (the flanks') and the same `index` (the central ranges
  of the window): `index` groups them, and `removeSVs()` removes the ranges
  of the whole pattern.
- Range of an inversion: on each genome, from its first to its last
  breakpoint region.  When inversions overlap, the _target_ range and the
  `query` range of one row do not hold the same alignments (first inversion
  of `Dbl b c A`: `A B` on the _target_ genome, `b c` on the _query_ genome).
  `score` is the width on the _target_ genome.
- Which junctions belong to which inversion: `patternInversions`, a list
  (internal data in `R/sysdata.rda`; `R/patternInversions.R` until
  2026-12-11) generated by `data-raw/StructuralVariantPatterns.R` (section "The simple
  inversions of each pattern"), with for each pattern and each inversion the
  junctions of the window on the _target_ genome (`t`) and on the _query_
  genome read in the direction of the flanks (`q`); junction i is between
  the i-th and the (i + 1)-th range.  The script enumerates the shortest
  series of inversions that give each pattern, flanks fixed, and follows
  each junction: an inversion cuts two junctions of the current arrangement,
  which are junctions of the _target_ genome or were made by an earlier
  inversion, and makes two, which are junctions of the _query_ genome or are
  cut by a later one.
  - No breakpoint reused (`X a Y`, both `Dbl`, the 18 `Tpl` of 5 central
    ranges): every cycle of the breakpoint graph has two junctions of each
    genome, each inversion is one cycle, and the series is unique up to the
    order of the inversions.
  - `Twi a b`: one cycle of three junctions; the two inversions share the
    middle one (`t` 1-2 and 2-3).
  - The 8 `Tpl` of 4 central ranges: cycles of 2 and 3 junctions.  One
    inversion is the cycle of 2; the two others share the cycle of 3: one
    has two regions on the _target_ genome and three on the _query_ genome,
    the other three and two.  A reused breakpoint cuts an adjacency made by
    the other inversion, whose gap is made of a part of each of two
    junctions: the breakpoint can be in either.
  - `patternReadings()` has one row per reading and per inversion.  With
    flanks on the minus strand, the _query_ genome is read backwards: `q`
    becomes `width - q`.
- `windowSVs()` matches the names of the windows to these rows with
  `S4Vectors::findMatches()` (imported: `utils` exports another function of
  that name, which a namespace without the import would find silently), and
  picks the ranges on each side of each junction in _target_ order and in
  _query_ order.  `svTable()` has two more columns, `tidx` and `qidx`, the
  ranges that the structural variant spans on each genome.
- `structuralVariantPatterns()`: `type` keeps the levels `Inv`, `Twi`,
  `Dbl`, `Tpl` (`patternTypes`), and a new `inversions` column gives the
  central ranges that each inversion spans on the _target_ genome (`A-B`,
  `B-C`).
- `inv2UCSCData()` selects `Inv a`, as its display needs one inverted range
  between two flanks.  The _Count Features_ template (removed on
  2026-12-11) selects `type == "Inv"`:
  its `inverted_width_target` now includes the inversions of the composite
  patterns, one width per inversion (`name == "Inv a"` would restore the
  former statistic).
- Tests: `bruteCycles()` computes the cycles of the breakpoint graph of a
  permutation vector independently of the generator, and
  `replayInversions()` applies inversions given by the junctions that they
  cut; the tests check, for the 60 readings, that the inversions are the
  cycles and, applied in some order, give the _query_ arrangement (patterns
  without reuse), and the shared junctions of the others.
- On the real alignment: the default call gives 1,990 rows instead of 1,988
  (2 `Twi a b`, 4 rows), and seven scales 2,080 instead of 2,075 (4
  `Twi a b`, 1 `Dbl b c A`).  The rows named `Inv a` or `Tra ...` and the
  remaining object are unchanged.  The double inversion (XSR, scale 250) is
  now two inversions of 36,117 and 79,868 bases with their own breakpoint
  regions.

### Unexplained structural variants (2026-12-10)

Input from the user (2026-12-10): keep track of the alignments removed
during the iterations by calling them "unexplained" structural variants,
which keeps track of their breakpoint regions.

- `iterateSVs(scales =)` reports each range that it drops as one structural
  variant of type and name `Unx`, in the same object as the others.  They
  replace `metadata(x)$dropped`, which is removed: `x[x$type == "Unx"]`
  holds the same ranges, with `scale`.  `metadata(x)` holds `remaining` only.
- `svTypes` is `Inv`, `Tra`, `Unx`, for `findSVs()` too (one set of levels,
  so that results can be combined); `findSVs()` never reports `Unx`.
- Ranges and strand: those of the dropped range (it has no flanks).
  `iteration` is 0 (dropped before the first iteration of the scale), and
  the rows of a scale come before its structural variants.
- Breakpoint regions (`unexplainedSVs()`): the gaps between the dropped
  range and the previous and next ranges on each genome, in the object from
  which it is dropped, when they are on the same sequence and at most `tol`
  bases away.  Neighbours are taken in the sorted order of the object for
  the _target_ genome, and in rank order for the _query_ genome.  Two
  neighbours dropped together share the region between them; a range alone
  on its sequences has none (for instance the last colinear range of a
  small sequence, dropped at a high scale: nothing differs there, but the
  range is removed, so it is reported).  As the object is coalesced, each
  of these junctions is a breakpoint.
- `svRanges(gb, svs)` is the part of `findSVs()` that turns a table of
  structural variants (`svTable()`) into a `GBreaks` object; `findSVs()` and
  `iterateSVs()` share it.
- The ranges that remain at the end are not reported as unexplained: they
  are in `metadata(x)$remaining`, and `flagPairs()` classifies their
  junctions.
- Tests: hand-built cases (shared region, `tol`, junctions on both genomes,
  ends of sequences), the definition (gaps to the neighbours by brute force
  at each scale) and symmetry under `swap()` on simulations with random
  widths.
- On the real alignment with seven scales: 2,269 rows (160 `Inv`, 1,920
  `Tra`, 189 `Unx`; 82, 47, 20, 20, 10 and 10 at the scales 250 to 8000).
  The other rows and the remaining object are unchanged, and the `Unx` rows
  are the ranges that were in `dropped`.  161 of the 189 have two regions on
  each genome; 27 of 369 _target_ regions and 11 of 349 _query_ regions have
  a width of zero; median width 1,690 (_target_) and 3,674 (_query_).
  Unexplained ranges cover 165,034 bases of the _target_ genome.

### Bottom-up: the windows of an object, whatever their pattern (2026-12-10)

Input from the user (2026-12-10): a bottom-up approach, possibly on a larger
dataset or through the `nf_GenomicBreaks` pipeline, where the patterns that
are not on the generated list but are more frequent than expected by chance
are reported.

- `findWindows(gb, maxCentral = 8, tol = Inf)` (`R/findWindows.R`,
  experimental) reports the windows of consecutive ranges that are one block
  on both genomes, have colinear flanks (the window reads `X ... Y`, or
  `y ... x` on the minus strand), hold no colinear neighbours and contain no
  smaller window with these properties.  No list is involved.  Output: a
  `GBreaks` object like that of `findSVs()` before the resolution of the
  composite inversions (span of the central ranges, strand of the flanks,
  `score`, all the junctions in `tbreaks` and `qbreaks`, `index`), with the
  `pattern` (flanks included, read in the direction of the flanks) and the
  `name` of the pattern in `structuralVariantPatterns()`, or `NA`.
- These windows are the irreducible conserved intervals of the two
  arrangements: two of them are disjoint or share a flank.  A window that
  contains another one is found after `removeSVs(gb, windows)`, which works
  because the output has the `index` and the ranges that `removeSVs()`
  checks.
- Code: `windowTable()` takes the names of the windows of all widths, and of
  the pairs, from one call to `windowPatterns()`; a window is kept when no
  pair in it reads `X Y` or `y x` (cumulative sum) and when no smaller kept
  window is within it (`findOverlaps(type = "within")`).
  `otherStrandName()` (`R/windowPatterns.R`) gives the name of a window on
  the other strand: reversed order, other case.
- When the genomes are swapped, a window on the plus strand has the inverse
  pattern; a window on the minus strand is also read from its other end
  (mirror image of the inverse).  `X b c A Y` and `X C a b Y` are mirror
  images of each other, and inverses of each other.
- Not explained does not follow from not listed: `X B A Y` (two exchanged
  neighbours) is not a pattern of the list, and `findSVs()` reports it as a
  transposition.  The sizes of the ranges matter too: a window that
  `findSVs()` explains when its ranges have equal sizes can stay in a real
  alignment, where the rule on moved ranges larger than what they moved
  over holds the transposition back.
- Chance is not modelled in the package (the choice is the user's, see
  below).  The numbers needed by the two models tried were computed outside
  the package, by enumeration of the signed permutations of 1 to 6 central
  ranges between fixed flanks, checked against the counts of
  `data-raw/StructuralVariantPatterns.R` (25, 208 and 2,121 coalesced
  windows of 3, 4 and 5 central ranges) and against the formulas of Ernst et
  al. for reversal distances 1 to 3.  Patterns that a window can have
  (coalesced, minimal): 1, 4, 23, 188, 1,930 and 23,784 for 1 to 6 central
  ranges.  By smallest number of rearrangements when a transposition of a
  segment, inverted or not, counts as one, like an inversion: 1 range: 1
  (one rearrangement); 2 ranges: 3 (one), 1 (two); 3 ranges: 22 (two), 1
  (three, `X a b c Y`); 4 ranges: 100 (two), 88 (three); 5 ranges: 80
  (two), 1,772 (three), 78 (four); 6 ranges: 11,907 (three), 11,877 (four).
  With inversions only, the 18 minimal patterns of 5 central ranges at
  distance 3 are the 18 listed `Tpl` patterns of that size; of the 40 of 4
  central ranges at distance 3, 8 are listed.
- Two models of chance were tried: (1) all the patterns that a window of a
  given number of central ranges can have are equally frequent; (2) the
  same within the patterns that also need the same number of
  rearrangements.  For a pattern seen `c` times among `N` windows of its
  group of `M` patterns, the expected number of patterns of the group seen
  at least `c` times is `M * P(Binomial(N, 1/M) >= c)`.  Neither model
  accounts for the density of rearrangements, which a simulation of
  independent inversions and transpositions at the observed rates would
  do: left for the user to decide.
- On the real alignment (one pair of genomes): 125 windows in the coalesced
  object, `X a Y` 105, `X B A Y` 16, `X a b Y` 2, `X B a Y` 1 and one window
  of 6 central ranges (`X E B D F A C Y`, 4 transpositions for `findSVs()`).
  `X B A Y` is the only pattern above chance (16 where 4.75 or 5.67 are
  expected; expected number of patterns at least as frequent: 4e-7 and
  8e-7).  4 windows in the object that remains after the default
  `iterateSVs()`, each seen once: `X a b c Y` (chr2:6013580-6016041, three
  neighbouring inversions; with scales of 500 or more its third range, 443
  bases on the _target_ genome, is dropped and `Twi a b` is found),
  `X D B A E C Y` (chr2:14450439-14517260), `X b A Y` and `X a c E b D Y`.
  In the last three, the first pass on the same pattern with ranges of equal
  sizes finds a transposition that the rule on larger moved ranges holds
  back in the alignment.  Removing the four windows and iterating again
  finds nothing more (433 ranges remain instead of 452).  No window in what
  remains after seven scales.  One alignment gives too few windows for a
  conclusion on the patterns that are not listed.
- `BreakpointsData` (suggested by the user as a source of more alignments,
  `https://oist.github.io/plessy_oikgenomes_drat/`) could not be installed
  from that address in the session of 2026-12-10: the host was refused by
  the session's network settings.  The user then gave the GitHub repository
  behind it (see the next section).

### The windows of 44 alignments (BreakpointsData, 2026-12-10)

`BreakpointsData` 3.11.0 was installed from the tarball of the drat
repository cloned from GitHub (`oist/plessy_oikgenomes_drat`,
`docs/src/contrib/`; the MD5 sum matches the `PACKAGES` index), and
`rtracklayer` from the distribution's packages, which `load_genomic_breaks()`
needs for GFF3 files.

- The package holds 44 pairwise alignments in GFF3 format: _Oikopleura
  dioica_ (18), _Ciona_ and other tunicates (14), _Drosophila_ (4),
  _Caenorhabditis_ (6), muntjacs (1), human and mouse chromosome 18 (1).
  5 are alignments of a genome to itself.  1,296,415 alignment blocks,
  204,309 ranges once coalesced (5 to 10,015 per alignment).  All are
  one-to-one and stranded.  The files of the nematodes and the muntjacs have
  their blocks in `match` rows only: `load_genomic_breaks()` needs
  `type = "match"` for them, and returns an empty object without warning
  with the default `match_part`.
- `Oidioi_pairwise_v3/OKI2018_I69_1.0__KUM-M3-7f.gff.gz` is the alignment of
  the MAF file used for the sanity checks: the same 15,086 target and query
  ranges and strands.  The two loaders order the sequence levels
  differently (alphabetically for MAF, by appearance for GFF3).  The opt-in
  tests therefore need no private file: set `GENOMICBREAKS_TEST_MAF` to
  `system.file("extdata/Oidioi_pairwise_v3/OKI2018_I69_1.0__KUM-M3-7f.gff.gz",
  package = "BreakpointsData")`.  `realAlignment()` retries with
  `type = "match"` when the default type loads nothing.
- Invariants, on each of the 44 alignments, all satisfied (440 of 440): the
  windows with a name are those in which `findSVs()` finds inversions; two
  windows share a flank at most; each listed window gives 1, 2, 2 or 3 rows;
  each inversion goes from its first to its last breakpoint region; windows
  and structural variants are the same when the genomes are swapped;
  nothing more to find and no colinear pair in what remains after
  `iterateSVs()`; every range is in what remains or in a structural variant;
  no listed window in what remains.  The opt-in test file was also run on
  five alignments of other clades (see the end of this section).
- Patterns that a minimal window can have, by enumeration: 1, 4, 23, 188,
  1,930, 23,784, 340,779 and 5,558,156 for 1 to 8 central ranges.
- Census (`findWindows()`, up to 8 central ranges, on the coalesced object
  and on what remains after the default `iterateSVs()`): 16,324 windows and
  477 patterns in the coalesced objects, of which 4,951 windows and 473
  patterns are not in the list; 1,842 windows and 299 patterns in what
  remains.  With `maxCentral = 23`: 16,515 windows, 191 of more than 8
  central ranges, 5 of 22 or 23 (the limit of the names).  The alignments
  of one set share genomes, and many pairs are present in both directions:
  the counts over alignments are not counts of independent events.
- Families, in the coalesced objects (windows of up to 23 central ranges,
  39 alignments of distinct genomes):

  | Family                                       | Windows | Mostly in                     |
  |----------------------------------------------|---------|-------------------------------|
  | 1 inversion (`X a Y`)                        | 10,195  | all sets                      |
  | 2 neighbouring inversions (`X a b Y`)        | 1,152   | _Oikopleura_ 913              |
  | 3 or more neighbouring inversions            | 273     | _Oikopleura_ 245              |
  | Overlapping inversions, `Dbl`                | 26      | _Oikopleura_ 21               |
  | Overlapping inversions, `Tpl`                | 0       |                               |
  | 2 exchanged neighbours (`X B A Y`)           | 1,698   | nematodes 713, _Ciona_ 546    |
  | 2 exchanged neighbours, one inverted         | 1,089   | _Oikopleura_ 469, nematodes   |
  | 3 or more in reverse order, none inverted    | 55      | _Ciona_, nematodes            |
  | 2 interleaved colinear series                | 149     | _Ciona_ 102, nematodes 34     |
  | No inversion, other order                    | 163     | _Ciona_, nematodes            |
  | Inversions and changes of order              | 1,715   | _Oikopleura_ 1,418            |

- The listed patterns of overlapping inversions are rarer than the average
  pattern of their size: 26 `Dbl` windows among the 916 windows of 3 central
  ranges (79.7 expected if the 23 possible patterns were equally frequent),
  and no `Tpl` window among the 635 and 316 windows of 4 and 5 central
  ranges (27.0 and 2.9 expected).  `iterateSVs()` finds 6 `Tpl` patterns in
  the 44 alignments (18 rows), all after the first iteration, 44 `Dbl` and
  1,409 `Twi`.
- Patterns that are not in the list and are above chance in one alignment
  at least (expected number of patterns at least as frequent below 0.05):
  22 in the coalesced objects and 16 in what remains with the first model,
  22 and 20 with the second one, 17 and 14 with both.  The second model can
  not test `X a b c Y`, the only pattern of 3 central ranges that needs
  three rearrangements.  The main candidates:
  - Runs of 3 or more neighbouring inversions (`X a b c Y`, `X a b c d Y`,
    `X a b c d e Y`): 199, 43 and 30 windows in the coalesced objects (20, 10
    and 13 alignments; _Oikopleura_, _Drosophila_, nematodes), 247, 54 and
    35 in what remains, where they are the most frequent windows that
    `findSVs()` does not explain.  The ranges are short in _Oikopleura_
    (median span of a single inversion 278 bases, of a run of three 1,878).
    Runs of 3 or more are 1.2 to 2.1 times more frequent than a geometric
    series fitted on the runs of 1 and 2 predicts in the 12 comparisons
    between _Oikopleura_ lineages (for instance 31 for 15.5 expected), and
    as frequent as predicted in _Drosophila_ (16 for 17.5).
  - Ranges in reverse order, none inverted (`X C B A Y`: 53 windows in the
    coalesced objects, 103 in what remains, 4 sets; `X D C B A Y`: 11 in
    what remains).
  - Interleaved colinear series (`X B D A C Y` 64, `X C A D B Y` 42,
    `X B D F A C E Y` 14, up to 14 central ranges), mostly in _Ciona_.  In
    the windows looked at, one region of a genome is aligned in alternation
    to two neighbouring regions of the other: the signature of a region in
    two copies in one of the assemblies, under a one-to-one alignment.
    `X B A Y` is the smallest member of this family, and `findSVs()`
    explains them all by transpositions.
  - Exchanged neighbours of which one is inverted (`X B a Y`, `X b A Y`):
    explained by a transposition when alone, but 395 windows remain after
    `iterateSVs()`: only the inverted range matches the pattern of a moved
    range, and it is not reported when it is the larger of the two.
- Explained or not: each pattern seen was given alone to `iterateSVs()`,
  with ranges of equal sizes.  In the coalesced objects, 886 of the 16,324
  windows have a pattern that is not explained even alone: the 273 runs of 3
  or more neighbouring inversions, the 55 reverse orders, 530 windows of
  198 patterns that mix inversions and changes of order, and 28 others.  The
  142 interleaved windows of up to 8 central ranges are all explained.  In
  what remains, 728 of the 1,842 windows have a pattern that is explained
  when alone (395 of them are exchanged neighbours of which one is
  inverted): in the alignment, the rule on larger moved ranges, or their
  neighbours, keep them from being found.
- The opt-in test file, on five alignments of other clades
  (`Dmel__Dmau_ASM438214v1`, `hg38_chr18__mm10_chr18`, `Bar2_p4__AOM-5-5f`,
  `nigoni_inopinata`, `C_rob_HT__C_int_P`): no failure (249 expectations
  each, 94 to 170 s).  One check is skipped with GFF3 files, which give no
  sequence lengths: reversing the _query_ sequences.
- `inv2UCSCData()` could be run once `rtracklayer` was installed: one record
  for `exampleInversion`, four for the yeast example of the package, and the
  error "No inversion found!" for a double inversion alone, as only the
  inversions of one range are displayed.
- Not done: no pattern was added to the list (the user decides), and no
  model of chance is in the package.

### Neighbouring inversions in _Oikopleura_: widths, sequences, one-to-one filter (2026-12-10)

The user asked whether the patterns that involve breakpoint reuse can be
trusted: how wide the aligned ranges and the breakpoint regions are, what
they contain, and whether they could come from duplicated regions that the
reduction to one-to-one alignments leaves out.  Investigated on six
alignments of `BreakpointsData` 3.11.0 (`Oidioi_pairwise_v3`) with the six
`BSgenome.Oidioi.*` packages of the same drat repository and LAST 1542:
three pairs between lineages (Okinawa–Osaka, Okinawa–Barcelona,
Osaka–Barcelona) and three within a lineage (Okinawa–Kume, Osaka–Aomori,
Barcelona–Bergen).  Objects: the windows of `findWindows()` (up to 23
central ranges, coalesced alignments) whose central ranges are all inverted
in place: 1,666 single inversions, 230 twins and 64 runs of 3 or more
between lineages; 202, 8 and 1 within.  The report, tables and scripts went
to the user, not to the repository.

- Widths between lineages (target genome, medians): inverted ranges 286
  (single), 265 (twin) and 261 bases (run), against 1,466 for all coalesced
  ranges; outer breakpoint regions 256 to 390, shared ones 307 (twin) and
  232 (run), against 280 for all unaligned regions between colinear
  alignments.  The shared region of a twin is under 50 bases on one genome
  in 32 of 230, under 20 bases in 11, and never under 50 bases on both.
- Content between lineages: the inverted ranges are not coding (half or more
  of the bases in coding sequence for 2.9 % of the single ones, 51 % of
  colinear alignments of the same widths), not annotated repeats (0.7 %),
  and aligned in one orientation only (local alignment score 0.49 per base
  in the reported orientation, 0.04 in the other; 0.6 % are similar to
  their own reverse complement).  The breakpoint regions hold fewer
  annotated repeats than other unaligned regions (11 to 14 % of the bases
  against 18 to 21 %) and are not coding.
- One-to-one filter, between lineages: with LAST without filtering, 97 to
  98 % of the inverted ranges have no other copy in their genome (colinear
  alignments: 96 %), and the best alignment in the other genome is the
  partner for 98 to 99.5 %.  By local alignment, 9 of 2,286 ranges have a
  colinear copy in a breakpoint region next to them.  The filter had no copy
  to choose from.
- Third lineage: 83 to 88 % of the inverted ranges that are aligned to the
  third genome from both genomes are inverted, at the same place, in one of
  the two other pairs and not in the other (the pairs were aligned
  independently); the product of the three alignment strands is + for 94 to
  100 %.  The ranges inverted on the Okinawa branch are all aligned between
  the two Okinawa assemblies and 1 % are inverted between them.
- Reuse of a breakpoint is not shown by a twin: two inversions with one
  common breakpoint and two inversions with breakpoints a few hundred bases
  apart give the same window.  In 15 of the 184 twins that can be placed on
  the tree, the two inversions are on different branches.  Twins are 1.4 to
  1.7 times more frequent than when the inverted ranges are shuffled within
  blocks of 20 consecutive short alignments that are not coding (2.6 to 3.8
  times when shuffled in the whole genome): most of the excess is local
  density.
- Within lineages the calls depend on the filter: 24 % of the inverted
  ranges have a second copy next to them (colinear on the other genome, or
  inverted on their own), 22 % are annotated repeats.  The moved ranges of
  the transpositions (`Tra`) have other copies in the genome for 61 to 87 %
  (16 to 44 % between lineages; control alignments 2 to 18 %): two
  insertions of one family of transposable elements at different places,
  one in each genome, are paired by a one-to-one alignment and reported as
  one transposition.
- Insertions (bridge regions of width zero on one genome), as in
  `vignettes/TandemSiteDuplications.Rmd` of `oist/LuscombeU_OikScrambling`:
  a duplicated site of 3 bases or more at 79 % of the 8,138 insertions
  within lineages and 44 % of the 1,562 between (5.5 % when the flanks are
  taken 30 bases farther), most often of 8 or 9 bases, then 4 (`TTAA`) and
  2 (`TA`); terminal inverted repeats at 63 % and 36 %.  The site is the sum
  of the bases shared at the start and at the end of the insertion, because
  the gap can be anywhere in the site: the region of the vignette
  (`AAGATACG`) has 6 + 2.  The transpositions within lineages give the same
  values at the places where the other genome has a junction of width zero.
- Consequences for the package, not done (the user decides): the vignette
  describes `Twi a b` as "two neighbouring inversions that share a
  breakpoint", which holds for the breakpoint region only; the width of the
  shared region is the resolution of a reuse and could be reported or
  filtered on; a structural variant whose ranges have several copies cannot
  be told from the object alone, it needs the sequences or the alignments
  before the reduction to one-to-one.

### Deferred: regions between colinear flanks (2026-12-10)

The user asked about a concept between _bridge region_ and _breakpoint
region_: in the patterns `X ... Y`, the unaligned regions between the ranges
could be stored as `GBreaks` objects, replacing the `tbreaks` and `qbreaks`
columns of `findSVs()` by a `GRangesList` of `GBreaks` (or a `GBreaksList`
class).

- Junction gaps do not pair one to one.  A window of `w` ranges has `w - 1`
  junctions on each genome, which can be paired by position in the direction
  of the flanks (`tbreaks` and `qbreaks` are each sorted along their genome,
  so their orders are opposite when the flanks are on the minus strand).
  Only the outer pairs share an end (the end of `X`, the start of `Y`): in
  `Twi a b`, the _target_ junction `A|B` joins the end of `A` to the start of
  `B`, and the _query_ junction `a|b` the start of `A` to the end of `B`.  In
  the breakpoint graph, the junctions of a window lie on cycles, where no
  pairing is canonical.  For transpositions the counts differ: the site has
  one _target_ junction (`X|Y`) and two _query_ junctions (`X|A`, `A|Y`), the
  payload region two and one.
- What pairs one to one is the region between two flanks that are colinear
  on both genomes, from the end of `X` to the start of `Y` on each genome.
  It maps the two genomes like a bridge region, but contains the rearranged
  ranges and the breakpoints of one structural variant: it is the bridge
  region that `X` and `Y` have once these ranges are removed.  Windows have
  one, equal to `range(tbreaks)` paired with `range(qbreaks)`; transpositions
  up to two, the payload region (_target_ `U...V` with _query_ `U|V`) and the
  site (_target_ `X|Y` with _query_ `X...Y`), which also tells which
  junctions belong to which place.
- Storage needs no new class: `splitAsList()` and `relist()` of a `GBreaks`
  object give a `CompressedGRangesList` whose elements are `GBreaks` objects
  with their `query` column, and `unlist()` gives a `GBreaks` object.  A
  `GBreaksList` class would only add a validity guarantee and list methods
  such as `swap()`.

Decision (user, 2026-12-10): add a column of these regions to `findSVs()`,
keeping `tbreaks` and `qbreaks`, when an application needs it.  Names
considered: _rearranged region_ (parallel to _bridge region_) and _pattern
region_.

### Decisions on the remaining questions (2026-12-11)

Asked before finishing the branch; the user's words are quoted where the
answer was not one of the proposed options.

- New patterns for the windows that `findSVs()` leaves unexplained (runs of
  3 or more neighbouring inversions, `X C B A Y`): none on this branch.
- Exchanged neighbours of which the larger one is inverted (`X B a Y`):
  keep the rule on exchanged ranges; they stay unexplained (395 windows after
  `iterateSVs()` in the 44 alignments of `BreakpointsData`).
- Twin inversions: "make it more conditional".  The help pages and the
  vignette say that the two inversions may share a breakpoint: their
  junction holds one breakpoint of both, or two close breakpoints.  The width
  of the shared region is shown in the vignette (section _Breakpoint
  regions_: the regions that two inversions of twins both list); no column
  and no filter.
- `load_genomic_breaks()` warns when a GFF3 file has no row of the requested
  type, and names the types of the file.
- Translocations: the prose of the vignettes _StructuralVariants_ and
  _GenomicBreaks_ says transposition.  The user asked to be prompted again
  if "transposition" implies a mechanism too strongly; asked, no answer, so
  the word was kept with a definition: `?findSVs` and the vignette say that
  it names a change of position whatever its mechanism, and that two
  insertions of one transposable element, one in each genome, can be seen
  as one.
- Citations of prior work in help pages: wait for a proper literature
  search.  The vignette ends with an AI-driven bibliography, marked as a
  seed for that search.
- `inverted_width_target`: "we do not need to count Dbl, Tpl etc. anymore.
  We have Inv, we have an iterative process, and we can count how many
  inversion breakpoints fall in other inversions.  Dbl and Tpl become
  implementation details of the pattern-match approach.  The package and the
  Rmd skeleton template in the package and in the nf_GBreaks pipeline can be
  simplified in what they report."  Done on this branch:
  `breakpointsInInversions()` (`R/breakpointsInInversions.R`), the template
  calls `iterateSVs()` and reports
  `inversion_breakpoints_in_inversions_target`, and the vignette presents
  the composite patterns as a means of finding inversions.  The `name`
  column keeps the pattern in which each inversion was found.  Not done: the
  pipeline `plessy_nf_GenomicBreaks`, whose `skeleton.Rmd` (v0.24.0.2, with
  the container of 0.24.0) reports `double_inv_width_target` and
  `twin_inv_width_target` from `flagAll()`; when it moves to this version,
  these two can go.
- Table of window patterns in the template, and a model of chance for
  window counts: not answered; nothing on this branch.
- `zoomOn()`: a region of several ranges is merged with `range()` (one
  range per pair of sequences; an error when there are several pairs).  A
  `reduce()` method for `GBreaks` objects was considered and not added
  (user: "it is range() that I wanted"): `reduce()` on a `GBreaks` object
  still uses the `GRanges` method, which returns the _target_ ranges merged
  per strand, without the `query` column.
- `breakpointsInInversions()`: a breakpoint region lies within an inversion
  when all its bases are between the first and the last base of the range
  of the inversion; a region of width zero, when the two bases on its sides
  are.  It is computed by `findOverlaps(type = "within")` on a probe that
  covers these two bases.  A region within several inversions is counted
  once; the breakpoints of all types of structural variants are counted, but
  only inversions contain.  Twin inversions give 0, overlapping ones 1 each,
  the inner of nested ones 2, an exchange of neighbours inside an inversion
  3 (the three junctions of its window).  With the template, on the LAST
  alignment of OKI2018.I69 and OSKA2016v1.9 (iterateSVs, scale 0, then the default):
  942 inversions, 689 transpositions, 30 inversion breakpoints in other
  inversions (10 for the longest pair of sequences).
- Test harness: the tests that read files of `inst/extdata` through
  `system.file()` fail when the package is sourced instead of installed (the
  error of `test-monkey_indices.R` in the earlier full runs of this
  session); pointing `system.file()` at the working copy's `inst/` runs them.

### Test: an inversion of 0.8 Mb between two haplotypes (2026-12-11)

The user gave a one-to-many alignment (LAST `o2m` of nf-core/pairgenomealign,
MAF, 17,710 alignments) of the alternate assembly of one _Oikopleura_
individual (_query_: PAR_alt, chr1_alt, chr2_alt) against its primary
assembly (_target_: PAR, XSR, YSR, chr1, chr2), with an inversion of about
0.8 Mb on PAR, as a test of the iterative approach, which must not be fitted
to this case.  The computations are not in the repository.

- One-to-many: the _query_ depth reaches 12, and consecutive pieces of the
  inverted segment overlap on the _query_ genome by 1 base to 5 kb.
  `precede()` does not see two ranges that overlap as neighbours, so the
  pieces stay apart: no inversion of 100 kb or more with the default scale
  or the ladder (0, 250, 500, 1000, 2000, 4000, 8000); 668 kb of it with
  (0, 1000, 4000, 16000, 64000).  `findSVs()`, `iterateSVs()` and
  `findWindows()` now warn when ranges overlap.
- `last-split` needs the alignments of each _query_ sequence together: run
  on the `o2m` file as it is (grouped by _target_ sequence), it left the
  _query_ depth at 12.  Sorted first (`maf-sort -n2 | last-split -m1e-5`):
  10,416 alignments, depth 1 on both genomes.  The pipeline's own `o2o` file
  is made the other way (the many-to-one alignment split on the _target_).
- One-to-one, default scale: not found (largest inversion 55 kb), 844 ranges
  remain.  Ladders (0, 250, 500, 1000, 2000, 4000, 8000) and (0, 1000, 4000,
  16000, 64000), both chosen before this test: found whole, PAR:4815385-5636063
  (821 kb) and PAR_alt:4669746-5411970 (742 kb), at the scales 500 and
  1000; 12 and 3 ranges remain in the whole alignment.
- What blocks at scale 0: 15 short alignments (44 to 674 bases, 12 from XSR
  or YSR, which the _query_ genome lacks) whose _query_ range is between the
  four pieces of the inverted segment, between it and its right flank, or
  between two pieces of that flank; two of them are side by side in one gap
  (the case of the section _Scales_ of `?findSVs`).
  After the scale 250 the inverted segment is one range, and one alignment
  of XSR (343 bases) remains on the _query_ genome between it and its right
  flank.  Neither pattern explains it: the site of a transposition needs two
  ranges on the same strand (here the inverted range and its flank), and its
  other place, on XSR, is between alignments to chr1_alt, not a payload
  region; the inversion needs its flanks adjacent on the _query_ genome.
  Relaxing the strand of the site would therefore not help; the scale 500
  drops it.
- The default scale (0) missed the large inversions in both real alignments
  tested: the ladder (0, 250, 500, 1000, 2000, 4000, 8000) became the
  default on the same day (see "Default scales" below).

### Default scales (2026-12-11)

The user, after the test above: "Regarding scales, having a default is
good.  Let's mark it experimental."

- `iterateSVs()` defaults to `scales = c(0, 250, 500, 1000, 2000, 4000,
  8000)`, marked experimental in its help page (section _Scales_ and the
  `scales` argument), in NEWS and in the vignette _Finding structural
  variants_.  The _Count Features_ template called `iterateSVs(coa)`, so it
  used the default; its text said so (templates removed the same day).
- A range alone on its sequence on both genomes is no longer dropped (the
  agent's decision, to confirm with the user): it keeps no ranges apart,
  and was reported as an unexplained structural variant without breakpoint
  regions.  Without this rule, the default would drop the whole remaining
  alignment of the example objects, whose blocks are 90 bases wide (for
  instance, `iterateSVs(exampleInversion)` would end with an `Unx` covering
  it).
- Examples in which ranges remain after the scale 0 (`hidden` and `ends` in
  the vignette, the examples of `findSVs()`, `flagPairs()` and
  `simulateRearrangements()`) pass `scales = 0` or small scales.  The
  reference of the test that compares `iterateSVs()` with its definition
  iterates with `scales = 0`.
- Statistics of the template that change, scale 0 then default (computed
  with `iterateSVs()` on the coalesced alignment, without rendering the
  template):
  - `OKI2018_I69_1.0__OSKA2016v1.9.gff.gz` of BreakpointsData (30,852
    alignments): `Inv` 974 then 1,132, `Tra` 656 then 733, `Unx` 0 then
    3,858; `inverted_width_target_Total` 632 kb then 967 kb;
    `translocated_width_target_Total` 936 kb then 1.65 Mb;
    `inversion_breakpoints_in_inversions_target` 32 then 58; 5 s then 23 s.
    Longest pair: `Inv` 287 then 328, `Tra` 116 then 138, breakpoints in
    inversions 4 then 12.  No inversion of 100 kb or more either way.
  - The one-to-one haplotype alignment of the test above (10,416
    alignments): `Inv` 59 then 79, `Tra` 1,637 then 1,798; inverted width
    243 kb then 1.38 Mb; breakpoints in inversions 2 then 12; inversions of
    100 kb or more 0 then 2.  On its longest pair (PAR and PAR_alt), the
    821 kb inversion is found at the scale 0 too: the alignments that kept
    its pieces apart came from the other sequences.

### Deferred: one-to-one and overlapping `GBreaks` objects (2026-12-11)

The user: "In a later work, we need to tidy this: o2o GBreaks object have a
special role, GBreaks that have overlapping ranges are also needed, and we
have to be careful to not mix or confuse them."

- Where things stand: `load_genomic_breaks()` does not record which
  reduction an alignment went through (`o2o`, `o2m`, `m2o`, `m2m`); the file
  name is the only trace.  `findSVs()`, `iterateSVs()` and `findWindows()`
  warn when ranges overlap.  `coalesce_contigs()` and what is built on it
  (`wholeGenomeClassification()`, the indices) assume a one-to-one
  alignment without checking.  The work on
  many-to-one alignments (branch `many_to_one`, `alignmentDepth()`) needs
  objects whose ranges overlap.

### Strand of the structural variants (2026-12-11)

The user plotted the structural variants of the one-to-one haplotype
alignment (`iterateSVs(gb) |> zoomOn(ROI1) |> makeOxfordPlots()`): the
821 kb inversion, on the `+` strand of its flanks, was drawn rising like a
colinear block.  The user: "I think that the way the strand is presented is
confusing."  Asked, the user chose:

- `findSVs()` and `iterateSVs()`: a structural variant is on the strand of
  its rearranged ranges, as any range of a `GBreaks` object.  An inversion
  is on the strand opposite to its flanks (`windowSVs()` flips the strand of
  the reading); a transposition is on the strand of its moved range
  (`transpositionSVs()`; `Tra Aa`, which was on `*`, too; the two ranges of
  `Tra B A` have the same strand); an unexplained structural variant stays
  on the strand of the dropped range.  Names are still read in the direction
  of the flanks.  The strand of the flanks is not kept in a column: it is
  the other one for `Inv` and `Tra a`, the same for `Tra A` and `Tra B A`,
  and undetermined for `Tra Aa`.
- `findWindows()`: windows stay on the strand of their flanks, as their
  central ranges can have both orientations; its help page says so.
- `makeOxfordPlots()` draws the `*` strand like the minus strand
  (`ifelse(strand == "+", ...)`): unstranded transpositions are drawn
  falling.  Not changed.

### Templates removed (2026-12-11)

The user, reviewing the pull request: "I have not used these templates for
years; let's remove them."  `inst/rmarkdown/templates` (_Count Features_ and
_Aggregate Results_) is removed.

- The pipeline `plessy_nf_GenomicBreaks` has its own `skeleton.Rmd`
  (checked at its commit `74baaf8`, v0.24.0.2).  It takes
  `system.file("extdata/contigs.genome.maf.gz", package = "GenomicBreaks")`
  as its default input, and it calls `flagColinearAlignments()` and
  `flagAll()`, which this branch removes: the pipeline must be updated
  before it uses this version of the package.
- The statistics of the template recorded in "Default scales" were computed
  with the package's template, before its removal.

### Review of the pull request, first comments (2026-12-11)

The user's comments, and what was done (more comments to come):

- `data-raw/StructuralVariantPatterns.R`: "If breakpoint graph theory is not
  essential to the explanation, please avoid its vocabulary and use the one
  from GenomicBreaks and Plessy 2024 (ranges, aligned regions, unaligned
  regions, etc.).  I find "adjascency" extremely difficult and vague for
  non-specialites (and myself)."  The script, the help pages of `findSVs()`
  and `structuralVariantPatterns()`, NEWS and the vignette now speak of range
  starts and ends, junctions (the place between two consecutive ranges of a
  genome), unaligned regions, shortest series of inversions and shared
  breakpoints, instead of extremities, adjacencies, cycles, scenarios and
  reused breakpoints.  Use these words in new text.  The test helper
  `bruteCycles()` keeps the theory, which is its method, and explains it in
  these words; the literature summarised in the vignette keeps its own terms.
- "Should the Checks be in this file or in the regression tests?"  The checks
  of the script test the enumeration with its search functions, so they stay
  there.  What `findSVs()` needs from the tables was already tested through
  `findSVs()` on all 30 patterns; a test now checks the internal tables
  directly.
- `R/patternInversions.R`: "shouldn't it be a lazy-loaded data instead?"
  Lazy-loaded data (`data/`) is not seen by the package's own functions when
  the package is not attached (checked with a test package: `pkg::f()` fails
  with "object not found").  The two generated tables are therefore internal
  data, `R/sysdata.rda`, which the script writes with `save()`; it holds only
  these two objects.  The harness of a session that sources the R files must
  also `load()` it.
- `breakpointsInInversions()`: GPos or IPos were suggested to simplify the
  probe made with `pmin()` and `pmax()`.  Not used: breakpoint regions are
  ranges of any width, not positions.  The probe now widens the zero-width
  regions explicitly with `resize()`, with the reason in a comment:
  `findOverlaps()` counts a zero-width range that borders a range as within
  it.
- "It would be nice if `removeSVs` would also work on the output of
  `iterateSVs`, at least for plotting purposes."  Without `index` column,
  `removeSVs()` now removes the ranges of `gb` that lie within a structural
  variant on the _target_ genome.  `removeSVs(gb, iterateSVs(gb))` gives the
  ranges of `metadata(sv)$remaining` (checked on the 200 simulations).
- Templates: see "Templates removed".

### Interactive Oxford plots (2026-12-11)

The user asked whether the plots of `makeOxfordPlots()` can be passed to
plotly for interactive zooming.  Tested with plotly 4.12.1 and ggplot2 4.0.3
on a real alignment of 149,217 ranges, `plotly::ggplotly()` runs without
warning, but:

- it drops the secondary axes, which carry the sequence names, and the
  breaks of the primary axes, which have no label and draw the lines between
  the sequences;
- it displays the coordinates of the concatenated axes;
- in SVG, it does not draw the segments shorter than about one pixel (the
  plot of the whole genomes was empty), and redraws in 2 s instead of 0.3 s
  with WebGL;
- it makes one trace per distinct colour (`col = "score"`: 47 s for 5,000
  ranges).

`oxfordPlotToPlotly()` (`R/oxfordPlotToPlotly.R`) therefore reads the breaks
and the labels in the scales of the plot (`p$scales$get_scales()`), writes
the names as tick labels (plotmath's `phantom()` becomes a hidden `<span>`),
draws the lines as shapes (the `minor` grid of plotly.js would need plotly
4.12.0, of 2026-01) and calls `toWebGL()`.  The text displayed at the pointer
is the `text` column that `makeOxfordPlots()` adds to its data: the
coordinates in the input object (`as.character()` of the ranges on both
genomes), mapped at the level of the plot, where an aesthetic unknown to
`ggplot2` gives no warning.  It costs 0.6 s and 18 MB on the alignment above.

Possible follow-up, agreed with the user (2026-12-12): if the `text` column
makes plots too heavy in memory in interactive sessions (24.5 MB instead of
6.6 MB of plot data for 149,217 ranges; exported PNG, SVG and PDF files are
unchanged), add a `hover = FALSE` option to `makeOxfordPlots()`.

Not done: a name is a tick label at the middle of its sequence, and is not
displayed when the middle is out of view (moving it would need JavaScript run
at each zoom); the text of an alignment is displayed near its two ends only.
The tests need `plotly` (`skip_if_not_installed()`).  Do not run `ggplotly()`
with `lifecycle_verbosity = "error"`: plotly 4.12.1 calls `is.ggplot()`,
deprecated in ggplot2 3.5.2.

### Oxford plots for presentation (2026-12-12)

The user asked for lighter SVG and PDF files, for a way to remove the
off-diagonal dots, for a look at the filtering step of LAST, and for a
vignette (`vignettes/OxfordPlots.Rmd`).  Measurements below: a one-to-one
alignment of two fish genomes of 0.9 Gb, 149,217 ranges, figure of 18 cm by
18 cm, R 4.5.3, ggplot2 4.0.3, svglite 2.2.2.

**Simplification** (`resolution`, `minPixels`; `simplifyOxfordData()` in
`R/makeOxfordPlots.R`).  A pixel is the longest axis divided by `resolution`.
An alignment is a line of slope 1 or -1 in the plot (`coord_fixed()`), on the
diagonal `y - slope * x`; a lane is `floor(diagonal / pixel)`.  The
alignments that have both ends in the same lane, between the same sequences
and of the same colour, are merged with `reduce()` on their _target_ ranges,
with `min.gapwidth = ceiling(pixel)`; the line goes from the start of the
first member to the end of the last one.  Consequences: lines that are not
merged keep their coordinates; a new line is at less than one pixel, along
the _query_ axis, of the alignments that it replaces (tested on jittered
simulations); the rows are in the order of the last member of each line, so
that crossing lines overlap as in the complete plot.

- Result: 26,177 lines at `resolution = 1e4`, in 0.5 s; 0.13 % of the pixels
  differ from the complete plot at 600 dpi, 0.09 % at 4 times zoom and 0.07 %
  at 16 times.  1,271 lines with `minPixels = 1`.  The data of the plot is
  4.6 MB instead of 24.5 MB.
- In images of low resolution, the lines of the simplified plot look
  thinner: in the complete plot, the smoothed edges of thousands of
  overlapping lines add up (at 96 dpi, 1,936 strongly inked pixels instead
  of 1,233 for the same lines).
- Do not snap coordinates to the pixels: lines of length zero are not drawn
  by the R devices, even with round ends.  A first prototype did (greedy
  chaining of snapped ends in an R loop, 2 min, 27,753 lines) and lost the
  dots.
- Limits: with `col = "score"`, only alignments of the same score are
  merged; a diagonal that runs along the border of two lanes is cut where it
  crosses it; `minPixels` also removes the short alignments that are not
  isolated but more than one pixel apart (plots of distant genomes are made
  of such alignments: the default is `0`).

**Graphics devices.**  Sizes in MB: complete plot, simplified, simplified
after `keepLinked()`, simplified with `minPixels = 1`.

| device | complete | simplified | linked | minPixels |
|---|---|---|---|---|
| `svglite` | 15.23 | 2.69 | 0.34 | 0.16 |
| `svglite`, `.svgz` | 0.68 | 0.30 | 0.04 | 0.02 |
| `grDevices::svg` | 34.89 | 6.29 | 0.82 | 0.42 |
| `pdf` | 0.52 | 0.22 | 0.04 | 0.02 |
| `cairo_pdf` | 0.80 | 0.27 | 0.05 | 0.03 |

`svglite` writes 102 bytes per line and `svg()` 234; `svglite` writes text
as `<text>` elements and `svg()` as glyph shapes; `pdf()` does not embed
fonts (`pdffonts`: Helvetica, not embedded) and `cairo_pdf()` does.  Rounding
the coordinates of the `svg()` file to two decimals, as `svglite` and `pdf()`
already do, gained 13 %.  In SVG, the spaces that start a text are ignored:
`svglite` writes each string of a plotmath `paste()` as one text, so that
`paste(name, " (-)")` lost its space; the visible labels are now single
strings.

**`keepLinked()`** (`R/keepLinked.R`) is the method of `maf-linked` (LAST).
LAST is under the GPL, version 3 or later, and this package declares
`BSD_3_clause` (with a placeholder `LICENSE` file, and GPL code from LAST
already in `src/`).  To leave the choice of a licence open, the code of
`maf-linked` was not read: the function was written from
`doc/maf-linked.rst` and `maf-linked --help`, and the points that they do
not define were settled by running the program on small cases:

- the distance is the number of bases between two ranges, zero when they
  overlap (`distance()`); a distance equal to `distance` links;
- on each genome the alignments are sorted by start, then end; alignments of
  same range are sorted on the _target_ genome by the name of their _query_
  sequence, compared as text, then by their position on it, and on the
  _query_ genome by their order in the file;
- the rule of the half compares the sum of the widths, counted twice where
  alignments overlap, with half of the length of the sequence (kept when
  equal).

It keeps the same alignments as `maf-linked` (archive of the main branch of
LAST, files dated 2026-12-03) on: the alignment above with seven sets of
values; 1,149 random objects of three kinds (uniform, clustered, on a coarse
grid so that ranges tie); the yeast example; the combined simulations with
five sets of values; the three cases of the test distributed with LAST
(`test/maf-linked-test.sh`: 16 and 3 alignments).
The tests compare it with a brute-force implementation of the definition
(`bruteLinked()`), and with `maf-linked` itself when the program is on the
`PATH` (skipped otherwise); the numbers kept in the simulations are in the
tests.  On the alignment above it keeps 124,560 ranges in 0.6 s.  It does
not remove every dot: in the simplified plot (`resolution = 1e4`), the lines
shorter than one pixel and more than two pixels away from every longer line
go from 23,227 to 495 (81 with `count = 10`); `minPixels = 1` removes all.

**Vignette.**  It simulates a pair of genomes of 100 Mb (36,802 alignments,
one-to-one, of which 3,500 isolated), as no alignment distributed with the
package is large enough.  Its interactive plot is only built when
`IN_PKGDOWN` is `true`, as it adds 4 MB to the HTML file.  Its table of file
sizes needs `svglite` and the Cairo devices.  Its last table gives the
measurements above, which the vignette can not recompute.

Not done: `pkgdown::build_site()` was not run (rendered with
`rmarkdown::render()` in both modes); the simplified plots were not opened
in a drawing program.

**To do, licence (asked by the user on 2026-12-12, not yet settled).**
Check the licence of the package before a release: `DESCRIPTION` declares
`BSD_3_clause + file LICENSE`, but `LICENSE` is a placeholder (year 2020,
holder "CW and CP, or maybe just OIST?"), `src/mcf_zstream.h` is GPLv3+ code
from LAST, and `keepLinked()` reimplements `maf-linked` (GPLv3+) from its
documentation (commit `d6d3cb5`, which can be reverted on its own).
Questions to settle: whether the package as a whole becomes GPL-3-or-later
(which would also allow porting LAST code directly), or stays BSD, in which
case `src/mcf_zstream.h` needs replacing and `keepLinked()` a decision.

**Orientation by covariance in LAST (2026-12-12).**  A patch for
`last-dotplot` (`--strands1=2`, `--strands2=2`) ports the method of
`orientQuerySeqLevels()`, over the gapless blocks instead of the whole
alignments; not submitted upstream.  It gave the same orientations as
`orientQuerySeqLevels()` for 694 sequences (300 random objects and the fish
alignment above).  Limit shared by both: within a pair of sequences, an
alignment far from the others weighs more than one near them, so a few
scattered alignments can outweigh a cluster.  On the test file `102.maf` of
LAST (one read aligned to many chromosomes) 11 of 22 chromosomes changed
orientation, chr19 among them, whose cluster of eight reverse-strand
alignments is outweighed by three alignments 16 to 46 Mb away.  Fine for
one-to-one genome alignments; not for reads or repeats.

### Showing structural variants in plots (2026-12-15)

Branch `oxford_regions`, prototype to be reviewed.  At the request of the
user, its new functions (`highlightRegions()`, `svTypeOfAlignments()`,
`addAdjacencies()`, `makeParallelPlot()`) and the use of any metadata column
in `col` of `makeOxfordPlots()` are marked experimental, so that breaking them
does not change the major version number.

- Decisions of the user: in Oxford plots, inversions are shown by their
  breakpoint dots (`highlightRegions(shape = "none")`) and the arrows of
  `addAdjacencies()`; in parallel plots (`makeParallelPlot()`), by arcs
  between their breakpoints above the target bar and below the query bar.
  The rectangles (`shape = "box"`, default) and the two arcs per inversion
  (`shape = "arc"`) of `highlightRegions()` remain available.
- Breakpoint dots are at the middle of the breakpoint regions, and the
  rectangles go to these middles, so that the dots are on their corners.
- `addAdjacencies()` can follow the target genome or the query genome.
- Idea for later: with the ancestral state from an outgroup, the arrows could
  follow the ancestral order of the blocks (for instance, follow the genome
  that kept it, or draw the ancestral adjacencies), so that the plot shows
  which genome was rearranged.
- Seen on a real alignment (M2F1 paternal against maternal haplotypes, PAR):
  a swap of two neighbours with one of them inverted (target A B, query B a;
  517 kb and 261 kb) is left in `metadata(sv)$remaining` by `iterateSVs()`;
  and a 4.9 Mb "translocation" on chr1 is called because of small alignments
  near the start of another chromosome.  Both deserve a look.
- Cropping a plot simplified for the whole genome (`resolution`) keeps the
  tolerance of one pixel of the whole genome: in a crop, merged lines can be
  several pixels away from the alignments.  A static zoom function should
  simplify for the window.

### Known issues

**Positions depend on the row order.**  The `index` column of `findSVs()`
gives positions in the object that it was given.  Any transformation of a
`GBreaks` object (subsetting, `sort()`, `c()`, `coalesce_contigs()`,
`reverse()`, `swap()`) can invalidate them without warning.  Recompute them
after a transformation; `removeSVs()` checks that `index` matches the
object.

**Transpositions** (`transpositionPlaces()`, internal, `R/transpositions.R`;
tested against a brute-force implementation of its definition on the stored
simulations):

- Transpositions are moves of one range, possibly inverted, on the same
  sequence or not; the type `Tra` of `findSVs()` covers both.  The example
  objects `exampleTranslocation*` and the statistic
  `translocated_width_target` (template of the pipeline
  `plessy_nf_GenomicBreaks`) keep their names (the prose of the vignettes
  was reworded on 2026-12-11).
- A move of range `A` is seen in two places of the _target_ order, both
  found on the _target_ ranges, without `swap()`:
  - the **payload region** `U A V`: three consecutive _target_ ranges, with
    `U` and `V` adjacent and colinear on the _query_.  `payload` column, on
    `U`: the position of the next range.
  - the **site** `X Y`: two consecutive _target_ ranges between which `A` is
    found on the _query_ (`X A Y`).  `site` column, on `X`: the position of
    `A`.  The pattern uses
    one indirect lookup: on the plus strand, the payload is `i + qnext0[i]`
    and the test is `qnext0[i] != 1 & qnext0[i] + qnext0[i + qnext0[i]] == 1`;
    on the minus strand (`Y A X` on the _query_), the payload is
    `i + 1 + qnext0[i + 1]` and the test is `qnext0[i + 1] != -1 &
    qnext0[i + 1] + qnext0[payload] == -1`.  Only `precede()` is used (since
    2026-12; `follow()` was used on the minus strand before).
  When both are seen, they point to the same payload; either can be missing,
  for instance when `A` is alone on its sequence in one genome.  Structural
  variants are built by pairing the two places through the position of the
  moved range (see `transpositionSVs()`).
- Before 0.25.0, the site was flagged with `both = TRUE`, by a `tra` flag on
  the _query_ ranges computed through `swap()`; that flag was on `Y` for
  minus-strand sites, and on the wrong row when _target_ ranges were
  duplicated.
- `tol` limits the distances between the ranges that must be adjacent:
  `U A V` on the _target_ and `U V` on the _query_ for payload regions,
  `X Y` on the _target_ and `X A Y` on the _query_ for sites.

**Strandless ranges** (strand `*`).  They come from (1) objects that are
unoriented as a whole, for instance made from reciprocal best hits, and (2)
_mapped regions_ (`bridgeRegions()`), which materialise the unaligned region
between two colinear alignments, possibly with a width of zero on one or both
genomes (in Plessy et al. 2024, some are new short introns).  Rule: process
when possible, ignore when needed, error when unavoidable.  The behaviour of
all functions on such ranges is **experimental** (stated in `NEWS.md` and in
an "Unstranded ranges (experimental)" section of the help pages), so that it
can change without a breaking change.  State (decided 2026-10-24):

- Inversions (`Inv`, `Twi`, `Dbl`, `Tpl`) are never found when a range of
  the pattern is unstranded.
- Colinearity treats `*` as compatible with both strands, as
  `GenomicRanges` does, and adjacency in either direction counts for `*`
  pairs.  Works on unoriented objects and on mapped regions of non-zero
  width.
- `coalesce_contigs()` merges unoriented objects.  In mixed objects, it
  coalesces the oriented ranges and absorbs the mapped regions that they
  contain on both genomes; other mapped regions are returned unchanged.
- `transpositionPlaces()` tests `*` ranges in both directions.  Extra
  ranges are then found as moved (target `X Y U A V`, query `X A Y U V`: `Y`
  and `U` too, because moving `A` over `Y U` is also moving `Y U` over `A`);
  this was accepted and documented in `?findSVs`.  A stricter criterion for
  unoriented data could require the moved range not to be adjacent to the
  flanks on the other genome.  A range can be both colinear with the next
  one and the `U` of a payload region: on `*` ranges, and when _query_ ranges
  overlap (on the minus strand, two overlapping ranges can both immediately
  precede the same range, making it colinear with one and the start of a
  payload region with the other).
- `permutationVector()` stops with an error on `*` ranges, which also stops
  `inversionDistance()` and `breakpointGraphProperties()`.
- Zero-width ranges: `precede()` reports a zero-width range as preceding
  itself (and `follow()` as following itself), and breaks ties by index.  The
  adjacency tests use `precedeZW()` and `followZW()`, which place zero-width
  ranges between the bases that surround them (done; tested by adding
  zero-width bridges to simulations, which must change neither the
  colinearity of the alignments nor the structural variants).

## Testing (please help here)

Verification today rests heavily on **vignettes + man-page examples**.

Unit tests are in `tests/testthat/` (**`testthat`**, edition 3); run them with
`R -e 'devtools::test()'`. Do **not** remove the existing vignette/@examples
coverage; add tests incrementally.

For structural variants, `simulateRearrangements()` and
`permutationVectorToGBreaks()` build test objects from known rearrangements or
signed permutations, and the simulations in
`inst/extdata/simulatedRearrangements.rds` can be compared with an
independent, brute-force implementation of a definition.

The simulated blocks all have the same width and the same spacing, and the
test objects are small.  `tests/testthat/test-realAlignment.R` runs the same
kind of checks on a real alignment when the environment variable
`GENOMICBREAKS_TEST_MAF` gives one (it is skipped otherwise): run it after
changes to the colinearity, pattern or transposition code, for instance with
`GENOMICBREAKS_TEST_MAF=/path/to/alignment.maf.gz Rscript -e
'devtools::test(filter = "realAlignment")'`.

**Use the lazy-loaded `example*` objects in the tests as much as possible.**
Build an object by hand only when no example fits, and in that case propose
a new example (in `data-raw/StructuralVariants.R`) when it would also fill a
missing role in the man-page examples.  Candidates from the hand-built
objects of the current tests:

- a transposition along one sequence, seen at both its payload region and
  its site (target `X Y U A V`, query `X A Y U V`; currently
  `permutationVectorToGBreaks(c(1, 3, 4, 2, 5))`);
- colinear alignments with their mapped regions, including zero-width ones
  and one of width zero on the query only (a new intron in the target);
- an unoriented object (all ranges on the `*` strand), as made from
  reciprocal best hits;
- an inversion triplet whose query adjacency is interrupted by range 1
  (regression test for the windows of two ranges, in
  `test-windowPatterns.R`).

Lift existing `@examples` into `expect_*` assertions. High-value candidates
include the colinearity/coalescing functions and the nucleotide-distance
functions (some distance functions are explicitly flagged as not-yet-proofread
in `NEWS.md`).
