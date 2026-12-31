# Size of the target-by-batch interaction

The quantity batch centering is meant to remove: how much the per-batch,
per-target mean log2 ratio varies across batches.

## Usage

``` r
interaction_size(R, ref_samples, batch)
```

## Arguments

- R:

  Matrix of log2 ratios.

- ref_samples:

  Reference sample names.

- batch:

  Named vector of batch labels.

## Value

A one-row tibble with the mean across-batch SD, the largest swing for
any single target, and the fraction of targets swinging more than 0.2
log2.
