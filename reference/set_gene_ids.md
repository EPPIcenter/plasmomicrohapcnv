# Assign gene ids to a loaded panel from a table

Sets, or resets, the gene each target belongs to without rebuilding the
panel – for instance to apply a curated annotation, to group flank
probes under the locus they flank, or to pool two genes as one locus
throughout.

## Usage

``` r
set_gene_ids(
  panel,
  map,
  target_col = "target_name",
  gene_col = "gene_id",
  unlisted = c("keep", "reset")
)
```

## Arguments

- panel:

  A `cnv_panel`.

- map:

  A data frame with target and gene columns.

- target_col, gene_col:

  Column names in `map`.

- unlisted:

  `"keep"` leaves targets absent from `map` as they are; `"reset"`
  returns them to their own target name, so `map` becomes the whole
  annotation.

## Value

The panel, with `gene_id` and `gene_annotated` updated.

## Details

A target listed more than once belongs to every gene listed for it
(joined with the panel's `gene_sep`). A listed target whose gene is
missing or empty reverts to its own target name, as in
[`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md).

Changing gene ids changes what `exclude_loci` and every `locus` argument
refer to, so apply this before handing the panel to
[`microhap_cnv()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/microhap_cnv.md).

## Examples

``` r
p <- cnv_panel(cnv_example$panel)
# pool geneB into geneA, so both are one locus everywhere
p2 <- set_gene_ids(p, data.frame(target_name = "t025", gene_id = "geneA"))
resolve_locus(p2, "geneA")
#> [1] "t019" "t020" "t021" "t022" "t023" "t024" "t025"
#> attr(,"label")
#> [1] "geneA"
```
