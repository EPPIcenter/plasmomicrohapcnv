# Create a MicrohapCNV

Convenience constructor for
[MicrohapCNV](https://eppicenter.github.io/plasmomicrohapcnv/reference/MicrohapCNV-class.md).

## Usage

``` r
microhap_cnv(data, panel, ...)
```

## Arguments

- data:

  Allele table or count matrix.

- panel:

  Panel annotation.

- ...:

  Passed to `MicrohapCNV$new()`, including tuning parameters.

## Value

A `MicrohapCNV` object.
