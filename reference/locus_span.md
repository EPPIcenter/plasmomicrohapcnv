# Genomic geometry of a locus or set of probes

Reports the span the probes cover, the largest gap between adjacent
probes, and — for two or more loci — the distance between them. Useful
for judging whether a set of co-called probes represents a contiguous
segment or scattered positions, and for stating how far a confirmatory
locus sits from the primary one.

## Usage

``` r
locus_span(panel, loci)
```

## Arguments

- panel:

  A `cnv_panel`.

- loci:

  A gene id, a vector of target ids, or a list of loci in any form
  [`resolve_locus()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/resolve_locus.md)
  accepts. List names become the `locus` labels.

## Value

A tibble with one row per locus, plus `gap_to_next` where more than one
locus is given and they share a chromosome.
