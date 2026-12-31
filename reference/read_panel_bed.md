# Read a BED-like panel file

Reads the insert BED format used by MIP and amplicon panel design tools,
where the fourth column is the target name and an attribute string
carries `ID=<gene>`.

## Usage

``` r
read_panel_bed(path, gene_from_attr = TRUE)
```

## Arguments

- path:

  Path to the file.

- gene_from_attr:

  Extract `gene_id` from an `ID=` attribute if present.

## Value

A tibble suitable for
[`cnv_panel()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/cnv_panel.md).
