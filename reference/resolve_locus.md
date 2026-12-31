# Resolve a locus to the targets it covers

Every function that takes a `locus` goes through this, so they all read
a locus the same way. A locus may be given as any mix of:

## Usage

``` r
resolve_locus(panel, locus)
```

## Arguments

- panel:

  A `cnv_panel`.

- locus:

  A locus, as described above.

## Value

A character vector of `target_name`, with a `"label"` attribute naming
the locus in outputs.

## Details

- gene ids:

  every target whose `gene_id` matches;

- target names:

  those targets;

- regions:

  a string `"chrom:start-end"` (commas allowed), or a data frame with
  `chrom`, `start` and `end` columns, one region per row. A target
  belongs to a region if it overlaps it.

The result is the union, in panel order. Several gene ids therefore make
one pooled locus, which is what a single-locus method such as `$call()`
or `$reciprocal()` does with them. To call several loci *separately*,
pass them to `$call_segment()` or
[`locus_span()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/locus_span.md)
as a list.

A value that is both a gene id and a target name is read as the gene. An
element that matches nothing is an error that names it, rather than
being dropped: a silently shortened locus is a different locus from the
one asked for. A target with no gene annotation carries its own name as
its gene id (see
[`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md)),
so it is reached by that name; to group such targets under one gene, use
[`set_gene_ids()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/set_gene_ids.md),
or give their region.

## Examples

``` r
p <- cnv_panel(cnv_example$panel)
resolve_locus(p, "geneA")
#> [1] "t019" "t020" "t021" "t022" "t023" "t024"
#> attr(,"label")
#> [1] "geneA"
resolve_locus(p, c("geneA", "geneB"))            # one pooled locus
#> [1] "t019" "t020" "t021" "t022" "t023" "t024" "t025"
#> attr(,"label")
#> [1] "geneA+geneB"
resolve_locus(p, "chr3:398000-401000")         # geneA by region
#> [1] "t019" "t020" "t021" "t022" "t023" "t024"
#> attr(,"label")
#> [1] "chr3:398000-401000"
```
