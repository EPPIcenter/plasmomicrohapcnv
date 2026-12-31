# Are a locus's top calls concentrated in one batch?

A real duplication follows geography or lineage, not the plate. Strong
enrichment of the top-scoring samples into one batch is the signature of
residual batch structure that normalisation did not absorb.

## Usage

``` r
batch_enrichment(scores, batch_col = "batch", n_top = 30)
```

## Arguments

- scores:

  A data frame with `specimen_name`, `l2r` and a batch column.

- batch_col:

  Name of the batch column.

- n_top:

  How many top-scoring samples to examine.

## Value

A tibble of batch composition with an `enrichment` ratio.
