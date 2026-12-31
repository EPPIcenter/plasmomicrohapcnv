# Build a panel annotation

Standardises target annotation into the form the rest of the package
expects, and validates it. Genomic coordinates are optional but strongly
recommended: they let the package report how far apart the probes
carrying a call actually are, which is what distinguishes a segmental
amplification from a single-probe artifact.

## Usage

``` r
cnv_panel(
  x,
  target_col = "target_name",
  chrom_col = "chrom",
  start_col = "start",
  end_col = "end",
  gene_col = "gene_id",
  hard_qc = NULL,
  soft_qc = NULL,
  qc_reason = NULL,
  gene_sep = ";",
  gene_map = NULL,
  ...
)
```

## Arguments

- x:

  A data frame of target annotation, or a path to a BED-like file.

- target_col, chrom_col, start_col, end_col, gene_col:

  Column names in `x`. Coordinates may be `NULL` if unavailable. The
  gene column is optional too: without it every target is its own locus.

- hard_qc, soft_qc:

  Either a character vector of `target_name` values, or the name of a
  logical column in `x`.

- qc_reason:

  Optional column naming why a target was flagged.

- gene_sep:

  Separator for a target that lies in more than one gene, e.g.
  `"geneA;geneB"`. Such a target belongs to each gene it names. `NULL`
  reads every gene id as a single opaque value.

- gene_map:

  Optional table of `target_name` and `gene_id` applied after loading,
  as
  [`set_gene_ids()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/set_gene_ids.md)
  does with `unlisted = "keep"`.

- ...:

  Additional columns to carry through, e.g. `insert_gc`.

## Value

A tibble with class `cnv_panel`, carrying `target_name`, `gene_id`,
coordinates where supplied, and logical `qc_hard` / `qc_soft`.

## Target QC has two tiers

They exist because "unusable" and "unusable *for normalisation*" are
different problems:

- `qc_hard`:

  Never used, for anything. A probe that does not work — one whose
  dispersion is an order of magnitude above the panel, a probe for the
  wrong organism, a probe with no coverage anywhere.

- `qc_soft`:

  Excluded from normalisation and batch clustering, but still available
  for **calling**. Tandem-repeat probes are the motivating case:
  upstream microhaplotype reconstruction is unreliable across a repeat,
  so they are poor references, but they may be the only coverage over
  part of a locus and their extra dispersion is handled by the
  inverse-variance weighting.

Dropping soft-QC probes from calling as well is a common and costly
mistake. On one panel used in development, excluding tandem-repeat
probes from a densely tiled gene left 4 of 23, all within a single
kilobase — enough to measure one position, not enough to test whether a
duplication spans the gene.

## Gene annotation

A target with no gene id – missing, empty, or no gene column at all –
takes its **target name** as its gene id, so it is a locus of its own
and can be named wherever a locus is expected. Intergenic flank probes
are the usual case. `gene_annotated` records which targets carried a
real gene id, and a message reports how many did not. Use
[`set_gene_ids()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/set_gene_ids.md)
to assign or replace gene ids from a table.
