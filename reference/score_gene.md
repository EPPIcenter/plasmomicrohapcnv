# Inverse-variance weighted locus score

Combines a locus's probes into one log2 ratio per sample. With weights
the combination is inverse-variance weighted; without, a median.

## Usage

``` r
score_gene(R, W, probes, ref_neg)
```

## Arguments

- R:

  Matrix of log2 ratios.

- W:

  Optional weight matrix of the same shape, from
  [`nb_ratio()`](https://eppicenter.github.io/plasmomicrohapcnv/reference/nb_ratio.md).

- probes:

  Probes belonging to the locus.

- ref_neg:

  Null sample names, used to standardise.

## Value

A tibble with `specimen_name`, `l2r` and `z`.
