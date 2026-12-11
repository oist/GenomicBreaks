# Represent inversions as UCSCData objects

Scan a
[`GBreaks`](https://oist.github.io/GenomicBreaks/reference/GBreaks-class.md)
object for inversions of one range between two flanks (structural
variants named `Inv a`, see
[`findSVs()`](https://oist.github.io/GenomicBreaks/reference/findSVs.md))
and return UCSC track object in
[`rtracklayer::UCSCData`](https://rdrr.io/pkg/rtracklayer/man/UCSCData-class.html)
format for export in BED12 format with a command such as
`rtracklayer::export(x, "test.bed", "BED")`. Each inversion is shown
with its flanks.

## Usage

``` r
inv2UCSCData(gb)
```

## Arguments

- gb:

  A `GBreaks` object, sorted.

## Value

Returns a `UCSCData` object.
